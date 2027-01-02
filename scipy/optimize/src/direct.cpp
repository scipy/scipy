/*
 * This C++ rewrite is based on NLopt's original DIRECT implementation:
 * https://github.com/stevengj/nlopt/tree/master/src/algs/direct
 * That implementation derives from DIRECT 2.0.4 by Gablonsky et al., and its
 * original MIT notice is retained in scipy/optimize/_direct/COPYING.
 *
 * This rewrite also adopts algorithmic improvements from NLopt's separate,
 * from-scratch C-DIRECT implementation by Steven G. Johnson:
 * https://github.com/stevengj/nlopt/tree/master/src/algs/cdirect
 * Its MIT notice is included below and in
 * LICENSES/LICENSE_NLopt_C-DIRECT.txt. For MCS-related improvements, only the
 * paper cited below was consulted; the MATLAB code was not inspected.
 *
 * Copyright (c) 2007-2014 Massachusetts Institute of Technology
 *
 * Permission is hereby granted, free of charge, to any person obtaining
 * a copy of this software and associated documentation files (the
 * "Software"), to deal in the Software without restriction, including
 * without limitation the rights to use, copy, modify, merge, publish,
 * distribute, sublicense, and/or sell copies of the Software, and to
 * permit persons to whom the Software is furnished to do so, subject to
 * the following conditions:
 *
 * The above copyright notice and this permission notice shall be
 * included in all copies or substantial portions of the Software.
 *
 * THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND,
 * EXPRESS OR IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF
 * MERCHANTABILITY, FITNESS FOR A PARTICULAR PURPOSE AND
 * NONINFRINGEMENT. IN NO EVENT SHALL THE AUTHORS OR COPYRIGHT HOLDERS BE
 * LIABLE FOR ANY CLAIM, DAMAGES OR OTHER LIABILITY, WHETHER IN AN ACTION
 * OF CONTRACT, TORT OR OTHERWISE, ARISING FROM, OUT OF OR IN CONNECTION
 * WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE SOFTWARE.
 *
 * W. Huyer and A. Neumaier, "Global Optimization by Multilevel Coordinate
 * Search," Journal of Global Optimization, 14(4), 331-355 (1999).
 * https://doi.org/10.1023/A:1008382309369
 */

#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <optional>
#include <stdexcept>
#include <string>
#include <type_traits>
#include <vector>

namespace py = pybind11;

namespace {

template <typename Real>
constexpr bool is_direct_real_v =
    std::is_same_v<Real, float> || std::is_same_v<Real, double>;

constexpr std::size_t mask_word_bits =
    std::numeric_limits<std::uint64_t>::digits;
// Amortize allocations while bounding unused space in the final chunk.
constexpr std::size_t rectangle_chunk_size = 256;
// Legacy DIRECT's absolute objective-value tie tolerance.
constexpr double legacy_tie_tolerance = 1e-13;

constexpr std::size_t mask_word_count(std::size_t dimension) {
    return (dimension + mask_word_bits - 1) / mask_word_bits;
}

enum class Termination {
    evaluation_limit = 1,
    iteration_limit = 2,
    target_reached = 3,
    volume_tolerance = 4,
    length_tolerance = 5,
    precision_limit = 6,
};

template <typename Real>
struct DirectOptions {
    Real eps;
    int maxfun;
    int maxiter;
    bool locally_biased;
    Real f_min;
    Real f_min_rtol;
    Real vol_tol;
    Real len_tol;
};

// Depths differ by at most one: level = n*minimum + number of shorter sides.
// One aggregate depth and a bitset replace an entire per-axis depth vector.
class DepthView {
public:
    DepthView(const int* level, const std::uint64_t* shorter)
        : level_(level), shorter_(shorter) {}

    int level() const {
        return *level_;
    }

    int minimum(std::size_t n) const {
        return *level_ / n;
    }

    bool is_shorter(std::size_t axis) const {
        return (shorter_[axis / mask_word_bits]
                & (std::uint64_t{1} << (axis % mask_word_bits))) != 0;
    }

private:
    friend class MutableDepthView;
    const int* level_;
    const std::uint64_t* shorter_;
};

class MutableDepthView {
public:
    MutableDepthView(int* level, std::uint64_t* shorter)
        : level_(level), shorter_(shorter) {}

    operator DepthView() const {
        return {level_, shorter_};
    }

    void assign(DepthView source, std::size_t mask_words) {
        *level_ = source.level();
        std::copy_n(source.shorter_, mask_words, shorter_);
    }

    void split(std::size_t axis, std::size_t n) {
        shorter_[axis / mask_word_bits] |=
            std::uint64_t{1} << (axis % mask_word_bits);
        ++*level_;
        if (*level_ % n == 0) {
            // All sides now share the next minimum depth.
            std::fill_n(shorter_, mask_word_count(n), std::uint64_t{0});
        }
    }

private:
    int* level_;
    std::uint64_t* shorter_;
};

template <typename Real>
class RectangleStore {
    static_assert(is_direct_real_v<Real>, "DIRECT requires float or double");

public:
    // A child changes one coordinate; retain that change and its parent only.
    struct Point {
        std::size_t parent;
        std::size_t axis;
        Real coordinate;
    };

    explicit RectangleStore(std::size_t dimension)
        : dimension_(dimension), mask_words_(mask_word_count(dimension)) {}

    std::size_t dimension() const {
        return dimension_;
    }

    std::size_t mask_words() const {
        return mask_words_;
    }

    std::size_t initial_center_index() const {
        return 2 * dimension_;
    }

    std::size_t size() const {
        return values_.size();
    }

    Real value(std::size_t index) const {
        return values_[index];
    }

    Real minimum_value() const {
        return minimum_value_;
    }

    DepthView depth(std::size_t index) const {
        const auto& chunk = chunks_[index / rectangle_chunk_size];
        return {
            chunk.levels.get() + index % rectangle_chunk_size,
            chunk.shorter.get() + (index % rectangle_chunk_size) * mask_words_,
        };
    }

    MutableDepthView mutable_depth(std::size_t index) {
        auto& chunk = chunks_[index / rectangle_chunk_size];
        return {
            chunk.levels.get() + index % rectangle_chunk_size,
            chunk.shorter.get() + (index % rectangle_chunk_size) * mask_words_,
        };
    }

    std::size_t append(Point point, DepthView depth, Real value) {
        const std::size_t index = size();
        if (index % rectangle_chunk_size == 0) {
            // Chunked storage keeps depth views valid as rectangles are added.
            chunks_.push_back({
                std::make_unique<Point[]>(rectangle_chunk_size),
                std::make_unique<int[]>(rectangle_chunk_size),
                std::make_unique<std::uint64_t[]>(
                    rectangle_chunk_size * mask_words_),
            });
        }
        values_.push_back(value);
        minimum_value_ = std::min(minimum_value_, value);
        chunks_[index / rectangle_chunk_size].points[
            index % rectangle_chunk_size] = point;
        mutable_depth(index).assign(depth, mask_words_);
        return index;
    }

    void center(std::size_t index, std::vector<Real>& result,
                std::vector<std::uint64_t>& seen) const {
        std::fill(result.begin(), result.end(), Real(0.5));
        std::fill(seen.begin(), seen.end(), std::uint64_t{0});
        std::size_t remaining = dimension_;
        // Center histories are immutable, unlike rectangle depths. Copy the
        // most recent saved coordinate to preserve its exact sampled bits.
        while (index != initial_center_index() && remaining != 0) {
            const auto& point = chunks_[index / rectangle_chunk_size].points[
                index % rectangle_chunk_size];
            const std::uint64_t bit =
                std::uint64_t{1} << (point.axis % mask_word_bits);
            auto& word = seen[point.axis / mask_word_bits];
            if ((word & bit) == 0) {
                result[point.axis] = point.coordinate;
                word |= bit;
                --remaining;
            }
            index = point.parent;
        }
    }

private:
    struct Chunk {
        std::unique_ptr<Point[]> points;
        std::unique_ptr<int[]> levels;
        std::unique_ptr<std::uint64_t[]> shorter;
    };

    std::size_t dimension_;
    std::size_t mask_words_;
    std::vector<Chunk> chunks_;
    // Selection frequently compares values, so keep them contiguous.
    std::vector<Real> values_;
    Real minimum_value_ = std::numeric_limits<Real>::infinity();
};

struct SplitPair {
    std::size_t axis;
    std::size_t plus_index;
};

template <typename Real>
py::array_t<Real> owned_array(const std::vector<Real>& values) {
    static_assert(is_direct_real_v<Real>, "DIRECT requires float or double");
    py::array_t<Real> result(values.size());
    std::copy(values.begin(), values.end(), result.mutable_data());
    return result;
}

template <typename Real>
struct EvaluationContext {
    static_assert(is_direct_real_v<Real>, "DIRECT requires float or double");

    py::object func;
    py::tuple args;
    py::object callback;
    std::vector<Real> last_point;  // Legacy callbacks see the last sampled x.
    py::object scalar_type = py::none();
    py::object float_type = py::type::of(py::float_(0.0));
    py::object asarray = py::module_::import("numpy").attr("asarray");

    Real evaluate(const py::array_t<Real>& point) {
        // The objective may mutate its input; preserve the sampled coordinates.
        last_point.assign(point.data(), point.data() + point.size());
        const py::object value = args.empty() ? func(point) : func(point, *args);
        const auto value_type = py::type::of(value);
        if (value_type.is(scalar_type)) {
            return value.cast<Real>();
        }
        const auto scalar = value_type.is(float_type)
            ? value : asarray(value).attr("item")();
        // py::float_ also parses strings; objective values must be numeric.
        if (!py::isinstance<py::float_>(scalar)
            && !py::isinstance<py::int_>(scalar)) {
            const auto type = py::type::of(scalar);
            if (!py::hasattr(type, "__float__")
                && !py::hasattr(type, "__index__")) {
                throw py::type_error("objective value must be a real number");
            }
        }
        const double number = py::float_(scalar);
        if constexpr (std::is_same_v<Real, float>) {
            if (std::isfinite(number)
                && std::abs(number) > std::numeric_limits<Real>::max()) {
                throw std::overflow_error(
                    "objective value cannot be represented in float32");
            }
        }
        return static_cast<Real>(number);
    }

    void invoke_callback() const {
        if (!callback.is_none()) {
            callback(owned_array(last_point));
        }
    }
};

// Cache geometric scales shared by rectangles at the same depth.
template <typename Real>
struct DirectScales {
    static_assert(is_direct_real_v<Real>, "DIRECT requires float or double");

    explicit DirectScales(int dimension) : dimension(dimension) {}

    int dimension;
    std::vector<Real> thirds{Real(1)};
    std::vector<Real> lengths;
    Real denominator = Real(1);
    Real length_denominator = Real(1);

    Real third(int level) {
        while (static_cast<int>(thirds.size()) <= level) {
            if constexpr (std::is_same_v<Real, float>) {
                // Avoid denominator overflow while the reciprocal is still nonzero.
                thirds.push_back(thirds.back() / Real(3));
            } else {
                // Preserve legacy float64 rounding by growing the denominator.
                denominator *= Real(3);
                thirds.push_back(Real(1) / denominator);
            }
        }
        return thirds[static_cast<std::size_t>(level)];
    }

    Real length(int level) {
        if (level < 0) {
            return std::numeric_limits<Real>::quiet_NaN();
        }
        while (static_cast<int>(lengths.size()) <= level) {
            const int cached_level = static_cast<int>(lengths.size());
            const int j = cached_level % dimension;
            // j sides are shorter by a factor of three; measure the half-diagonal.
            const Real weight =
                std::sqrt(Real(dimension - j) + Real(j) / Real(9)) * Real(0.5);
            if constexpr (std::is_same_v<Real, float>) {
                lengths.push_back(weight * third(cached_level / dimension));
            } else {
                if (cached_level != 0 && j == 0) {
                    length_denominator *= Real(3);
                }
                lengths.push_back(weight / length_denominator);
            }
        }
        return lengths[static_cast<std::size_t>(level)];
    }
};

// Ordered size groups avoid scanning all rectangles during selection.
// Within each group, retain the legacy objective and tie ordering.
template <typename Real>
class LevelIndex {
    static_assert(is_direct_real_v<Real>, "DIRECT requires float or double");

public:
    LevelIndex(const RectangleStore<Real>& rectangles, bool locally_biased)
        : rectangles_(rectangles), locally_biased_(locally_biased) {}

    void insert(std::size_t index);
    void insert_pair(std::size_t plus_index);
    void erase(std::size_t index);
    bool empty() const {
        return levels_.empty();
    }
    const std::vector<std::size_t>& select(Real eps, DirectScales<Real>& scales);

private:
    struct Candidate {
        std::size_t index;
        Real size;
    };

    int level(std::size_t index) const {
        const auto depth = rectangles_.depth(index);
        return locally_biased_
            ? depth.minimum(rectangles_.dimension()) : depth.level();
    }

    using Iterator = std::vector<std::size_t>::iterator;
    Iterator insertion_position(
        std::vector<std::size_t>& list, Iterator start, Real value);

    const RectangleStore<Real>& rectangles_;
    bool locally_biased_;
    std::map<int, std::vector<std::size_t>> levels_;
    // Reuse selection scratch to avoid repeated allocations across iterations.
    std::vector<Candidate> candidates_;
    std::vector<bool> is_selected_;
    std::vector<std::size_t> selected_;
};

template <typename Real>
typename LevelIndex<Real>::Iterator LevelIndex<Real>::insertion_position(
    std::vector<std::size_t>& list, Iterator start, Real value)
{
    return std::upper_bound(
        start, list.end(), value, [&](Real val, std::size_t other) {
            return val < rectangles_.value(other);
        });
}

template <typename Real>
void LevelIndex<Real>::insert_pair(std::size_t plus_index)
{
    const std::size_t minus_index = plus_index + 1;
    auto& list = levels_[level(plus_index)];
    const Real plus_value = rectangles_.value(plus_index);
    const Real minus_value = rectangles_.value(minus_index);
    const bool minus_first = minus_value < plus_value;
    const bool head_tie = !list.empty()
        && plus_value < rectangles_.value(list.front())
        && minus_value == rectangles_.value(list.front());
    const std::size_t first = minus_first ? minus_index : plus_index;
    const std::size_t second = minus_first ? plus_index : minus_index;
    auto position = list.insert(
        insertion_position(list, list.begin(), rectangles_.value(first)), first);
    if (head_tie) {
        // Legacy puts the minus rectangle before an equal head.
        ++position;
    } else {
        position = insertion_position(list, position + 1, rectangles_.value(second));
    }
    list.insert(position, second);
}

template <typename Real>
void LevelIndex<Real>::insert(std::size_t index)
{
    auto& list = levels_[level(index)];
    const Real value = rectangles_.value(index);
    list.insert(insertion_position(list, list.begin(), value), index);
}

template <typename Real>
void LevelIndex<Real>::erase(std::size_t index)
{
    auto level_it = levels_.find(level(index));
    auto& list = level_it->second;
    const auto position = std::find(list.begin(), list.end(), index);
    list.erase(position);
    if (list.empty()) {
        levels_.erase(level_it);
    }
}

template <typename Real>
const std::vector<std::size_t>& LevelIndex<Real>::select(
    Real eps,
    DirectScales<Real>& scales)
{
    const Real minimum = rectangles_.minimum_value();
    const Real threshold = std::min(minimum - eps * std::abs(minimum), minimum);

    candidates_.clear();
    candidates_.reserve(levels_.size());
    // Only the best rectangle at each size enters the initial selection.
    for (const auto& [level, list] : levels_) {
        const Real size = locally_biased_
            ? scales.third(level) : scales.length(level);
        candidates_.push_back({list.front(), size});
    }
    is_selected_.assign(candidates_.size(), true);
    // Bound feasible Lipschitz slopes against larger and smaller rectangles.
    for (std::size_t j = candidates_.size(); j-- > 0;) {
        const auto [candidate_index, candidate_size] = candidates_[j];
        const Real candidate_value = rectangles_.value(candidate_index);
        Real lower_slope = std::numeric_limits<Real>::infinity();
        Real greater_slope = Real(0);

        for (std::size_t i = 0; i < j; ++i) {
            const auto [other_index, other_size] = candidates_[i];
            // Match legacy's rounded denominator on x87.
            const Real size_gap = other_size - candidate_size;
            const Real slope =
                (rectangles_.value(other_index) - candidate_value)
                / size_gap;
            if (slope <= Real(0)) {
                is_selected_[j] = false;
                break;
            }
            lower_slope = std::min(lower_slope, slope);
        }
        if (!is_selected_[j]) {
            continue;
        }
        for (std::size_t i = j + 1; i < candidates_.size(); ++i) {
            if (!is_selected_[i]) {
                continue;
            }
            const auto [other_index, other_size] = candidates_[i];
            const Real size_gap = other_size - candidate_size;
            const Real slope =
                (rectangles_.value(other_index) - candidate_value)
                / size_gap;
            if (slope <= Real(0)) {
                is_selected_[j] = false;
                break;
            }
            greater_slope = std::max(greater_slope, slope);
        }
        if (!is_selected_[j]) {
            continue;
        }
        if (greater_slope <= lower_slope) {
            if (candidate_value - lower_slope * candidate_size > threshold) {
                is_selected_[j] = false;
            }
        } else {
            is_selected_[j] = false;
        }
    }

    selected_.clear();
    for (std::size_t i = 0; i < candidates_.size(); ++i) {
        if (is_selected_[i]) {
            selected_.push_back(candidates_[i].index);
        }
    }
    if (!locally_biased_) {
        // Original DIRECT also divides near-tied rectangles at selected sizes.
        const std::size_t n_selected = selected_.size();
        for (std::size_t i = 0; i < n_selected; ++i) {
            const std::size_t anchor = selected_[i];
            const auto& level_rectangles = levels_.at(level(anchor));
            for (std::size_t j = 1; j < level_rectangles.size(); ++j) {
                const std::size_t index = level_rectangles[j];
                if (rectangles_.value(index) - rectangles_.value(anchor)
                    > Real(legacy_tie_tolerance)) {
                    break;
                }
                selected_.push_back(index);
            }
        }
    }
    return selected_;
}

template <typename Real>
void divide_depths(
    MutableDepthView center_depth,
    RectangleStore<Real>& rectangles,
    const std::vector<SplitPair>& pairs,
    std::vector<std::size_t>& sorted_axes)
{
    static_assert(is_direct_real_v<Real>, "DIRECT requires float or double");
    sorted_axes.resize(pairs.size());
    std::iota(sorted_axes.begin(), sorted_axes.end(), 0);
    // Split promising axes first; equal values retain their sampling order.
    std::stable_sort(
        sorted_axes.begin(), sorted_axes.end(),
        [&pairs, &rectangles](std::size_t a, std::size_t b) {
            const std::size_t a_index = pairs[a].plus_index;
            const std::size_t b_index = pairs[b].plus_index;
            const Real a_value =
                std::min(rectangles.value(a_index),
                         rectangles.value(a_index + 1));
            const Real b_value =
                std::min(rectangles.value(b_index),
                         rectangles.value(b_index + 1));
            return a_value < b_value;
        });

    // Children inherit only the splits already made, preserving the partition.
    for (std::size_t axis_index : sorted_axes) {
        const auto& pair = pairs[axis_index];
        center_depth.split(pair.axis, rectangles.dimension());
        rectangles.mutable_depth(pair.plus_index).assign(
            center_depth, rectangles.mask_words());
        rectangles.mutable_depth(pair.plus_index + 1).assign(
            center_depth, rectangles.mask_words());
    }
}

template <typename Real>
std::string termination_message(
    Termination status, const DirectOptions<Real>& options)
{
    switch (status) {
    case Termination::evaluation_limit:
        return "Maximum number of function evaluations reached: maxfun="
            + std::to_string(options.maxfun);
    case Termination::iteration_limit:
        return "Maximum number of iterations reached, maxiter="
            + std::to_string(options.maxiter);
    case Termination::target_reached:
        return "The best function value found is within a relative error="
            + py::str(py::float_(options.f_min_rtol)).cast<std::string>()
            + " of the (known) global optimum f_min";
    case Termination::volume_tolerance:
        return "The volume of the hyperrectangle containing the lowest "
            "function value found is below vol_tol="
            + py::str(py::float_(options.vol_tol)).cast<std::string>();
    case Termination::length_tolerance:
        return "The side length measure of the hyperrectangle containing "
            "the lowest function value found is below len_tol="
            + py::str(py::float_(options.len_tol)).cast<std::string>();
    case Termination::precision_limit:
        return "No hyperrectangles can be refined further at "
            "floating-point precision.";
    }
    throw std::logic_error("Unknown DIRECT termination status");
}

template <typename Real>
py::dict minimize(
    py::object func,
    py::array_t<Real, py::array::c_style | py::array::forcecast> lower,
    py::array_t<Real, py::array::c_style | py::array::forcecast> upper,
    py::tuple args,
    const DirectOptions<Real>& options,
    py::object callback)
{
    static_assert(is_direct_real_v<Real>, "DIRECT requires float or double");
    // The private native entry point must not read malformed bounds out of range.
    if (lower.ndim() != 1 || upper.ndim() != 1
        || lower.shape(0) != upper.shape(0)) {
        throw py::value_error(
            "lower and upper bounds must be 1-D arrays of equal length");
    }
    const py::ssize_t n = lower.shape(0);
    if (n == 0) {
        throw py::value_error("DIRECT requires at least one dimension, got 0");
    }
    std::vector<Real> ranges(static_cast<std::size_t>(n));
    std::vector<Real> scaled_lower(static_cast<std::size_t>(n));
    for (py::ssize_t i = 0; i < n; ++i) {
        if constexpr (std::is_same_v<Real, float>) {
            if (!(lower.data()[i] < upper.data()[i])
                || !std::isfinite(lower.data()[i])
                || !std::isfinite(upper.data()[i])) {
                throw py::value_error(
                    "bounds must be finite and satisfy lower < upper in float32");
            }
        }
        const Real range = upper.data()[i] - lower.data()[i];
        const Real offset = lower.data()[i] / range;
        if constexpr (std::is_same_v<Real, float>) {
            if (!std::isfinite(range) || !std::isfinite(offset)) {
                throw py::value_error(
                    "bounds normalization cannot be represented in float32");
            }
        }
        ranges[i] = range;
        scaled_lower[i] = offset;
    }
    EvaluationContext<Real> context{
        std::move(func), std::move(args), std::move(callback), {},
    };
    context.scalar_type = py::dtype::of<Real>().attr("type");
    std::vector<Real> center(static_cast<std::size_t>(n), Real(0.5));
    RectangleStore<Real> rectangles(static_cast<std::size_t>(n));
    int center_level = 0;
    std::vector<std::uint64_t> center_mask(rectangles.mask_words(), 0);
    std::vector<std::uint64_t> seen(rectangles.mask_words(), 0);
    MutableDepthView center_depth{&center_level, center_mask.data()};
    std::vector<SplitPair> pairs;
    pairs.reserve(static_cast<std::size_t>(n));
    std::vector<std::size_t> sorted_axes;
    sorted_axes.reserve(static_cast<std::size_t>(n));
    LevelIndex<Real> levels(rectangles, options.locally_biased);
    DirectScales<Real> scales(static_cast<int>(n));
    Real best_value = std::numeric_limits<Real>::infinity();
    std::vector<Real> best_point(static_cast<std::size_t>(n));
    const std::size_t initial_center_index = rectangles.initial_center_index();
    std::size_t best_index = initial_center_index;
    std::int64_t nfev = 0;
    int nit = 0;

    auto physical_coordinate = [&](std::size_t axis, Real coordinate) {
        // Preserve the legacy affine-transform order for float64 trace parity.
        const Real physical = (coordinate + scaled_lower[axis]) * ranges[axis];
        if constexpr (std::is_same_v<Real, float>) {
            if (!std::isfinite(physical)) {
                throw py::value_error(
                    "bounds transformation cannot be represented in float32");
            }
        }
        return physical;
    };

    auto can_refine_axis = [&](std::size_t axis, Real delta) {
        const Real coordinate = center[axis];
        const Real physical = physical_coordinate(axis, coordinate);
        const Real plus = coordinate + delta;
        const Real minus = coordinate - delta;
        // Descendant centers can move beyond the immediate sample pair,
        // up to the side's half-width, before physical rounding collapses.
        const Real half_width = Real(1.5) * delta;
        return (plus != coordinate || minus != coordinate)
            && (physical_coordinate(axis, coordinate + half_width) != physical
                || physical_coordinate(axis, coordinate - half_width)
                    != physical);
    };

    auto sample = [&](const Real* point) -> std::optional<Real> {
        if (nfev >= options.maxfun) {
            return std::nullopt;
        }
        // Owning arrays let the objective retain inputs without aliasing state.
        py::array_t<Real> physical(n);
        Real* physical_data = physical.mutable_data();
        for (py::ssize_t i = 0; i < n; ++i) {
            physical_data[i] = physical_coordinate(i, point[i]);
        }
        Real value = context.evaluate(physical);
        if (std::isnan(value)) {
            value = std::numeric_limits<Real>::infinity();
        }
        ++nfev;
        if (nfev == 1 || value < best_value) {
            best_point = context.last_point;
        }
        if (value < best_value) {
            best_value = value;
            // The initial center is stored after its 2*n sampled neighbors.
            best_index = nfev == 1 ? initial_center_index : rectangles.size();
        }
        return value;
    };

    auto make_result = [&](Termination status) {
        const std::string message = termination_message(status, options);
        py::dict result;
        result["x"] = owned_array(best_point);
        result["fun"] = context.scalar_type(best_value);
        result["status"] = static_cast<int>(status);
        result["success"] = status == Termination::target_reached
            || status == Termination::volume_tolerance
            || status == Termination::length_tolerance;
        result["message"] = message;
        result["nfev"] = nfev;
        result["nit"] = nit;
        return result;
    };

    auto sample_pair = [&](std::size_t parent_index, DepthView parent_depth,
                           std::size_t axis, Real delta, Real parent_value) -> bool {
        const Real coordinate = center[axis];
        const Real physical = physical_coordinate(axis, coordinate);
        const bool collapsed =
            physical_coordinate(axis, coordinate + delta) == physical
            && physical_coordinate(axis, coordinate - delta) == physical;
        const std::size_t plus_index = rectangles.size();
        // Reuse collapsed samples but keep child geometry for later refinement.
        for (int side = 0; side < 2; ++side) {
            center[axis] = side == 0 ? coordinate + delta : coordinate - delta;
            const auto value = collapsed
                ? std::optional<Real>(parent_value) : sample(center.data());
            if (!value) {
                return false;
            }
            rectangles.append(
                {parent_index, axis, center[axis]}, parent_depth, *value);
        }
        center[axis] = coordinate;
        pairs.push_back({axis, plus_index});
        return true;
    };

    // Initialize the unit-cube center and the neighboring thirds on each axis.
    const Real initial_value = sample(center.data()).value();
    for (py::ssize_t i = 0; i < n; ++i) {
        if (!sample_pair(
                initial_center_index, center_depth, i, Real(1) / Real(3),
                initial_value)) {
            return make_result(Termination::evaluation_limit);
        }
    }
    divide_depths(center_depth, rectangles, pairs, sorted_axes);
    for (const auto& pair : pairs) {
        levels.insert_pair(pair.plus_index);
    }
    const std::size_t center_index = rectangles.append(
        {initial_center_index, 0, Real(0.5)}, center_depth, initial_value);
    levels.insert(center_index);
    ++nit;

    Termination status = Termination::iteration_limit;
    while (nit < options.maxiter) {
        const auto& selected = levels.select(options.eps, scales);
        for (std::size_t index : selected) {
            const auto parent_depth = rectangles.depth(index);
            levels.erase(index);
            const int min_depth = parent_depth.minimum(n);
            const Real delta = scales.third(min_depth + 1);
            rectangles.center(index, center, seen);
            bool can_refine = false;
            for (py::ssize_t axis = 0; axis < n; ++axis) {
                const Real axis_delta = parent_depth.is_shorter(axis)
                    ? scales.third(min_depth + 2) : delta;
                if (can_refine_axis(axis, axis_delta)) {
                    can_refine = true;
                    break;
                }
            }
            if (!can_refine) {
                // Retire from selection without discarding sampled values.
                continue;
            }
            pairs.clear();
            for (py::ssize_t axis = 0; axis < n; ++axis) {
                if (!parent_depth.is_shorter(static_cast<std::size_t>(axis))) {
                    if (!sample_pair(
                            index, parent_depth, axis, delta,
                            rectangles.value(index))) {
                        return make_result(Termination::evaluation_limit);
                    }
                }
            }
            divide_depths(
                rectangles.mutable_depth(index), rectangles, pairs, sorted_axes);
            for (const auto& pair : pairs) {
                levels.insert_pair(pair.plus_index);
            }
            levels.insert(index);
        }
        ++nit;

        // Preserve legacy stopping priority at completed iteration boundaries.
        const auto best_depth = rectangles.depth(best_index);
        const Real volume = scales.third(best_depth.level());
        if (options.vol_tol > 0 && volume <= options.vol_tol) {
            status = Termination::volume_tolerance;
            break;
        }
        const Real length =
            options.locally_biased
                ? scales.third(best_depth.minimum(n))
                : scales.length(best_depth.level());
        if (options.len_tol > 0 && length <= options.len_tol) {
            status = Termination::length_tolerance;
            break;
        }
        const Real denominator =
            options.f_min == Real(0) ? Real(1) : std::abs(options.f_min);
        if (std::isfinite(options.f_min)
            && (best_value - options.f_min) / denominator
                <= options.f_min_rtol) {
            status = Termination::target_reached;
            break;
        }
        if (nfev >= options.maxfun) {
            status = Termination::evaluation_limit;
            break;
        }
        if (levels.empty()) {
            status = Termination::precision_limit;
            break;
        }

        context.invoke_callback();
    }

    return make_result(status);
}

template <typename Real>
Real cast_option(double value, const char* name) {
    static_assert(is_direct_real_v<Real>, "DIRECT requires float or double");
    if (std::isfinite(value)
        && std::abs(value) > std::numeric_limits<Real>::max()) {
        throw py::value_error(
            std::string(name) + " cannot be represented in float32");
    }
    const Real converted = static_cast<Real>(value);
    if (value != 0 && converted == Real(0)) {
        throw py::value_error(
            std::string(name) + " cannot be represented in float32");
    }
    return converted;
}

py::dict minimize_dispatch(
    py::object func,
    py::array lower,
    py::array upper,
    py::tuple args,
    double eps,
    int maxfun,
    int maxiter,
    bool locally_biased,
    double f_min,
    double f_min_rtol,
    double vol_tol,
    double len_tol,
    py::object callback)
{
    const bool single = lower.dtype().is(py::dtype::of<float>());
    if (single != upper.dtype().is(py::dtype::of<float>())) {
        throw py::type_error("lower and upper bounds must have matching dtypes");
    }
    auto run = [&](auto scalar) {
        using Real = decltype(scalar);
        DirectOptions<Real> options{};
        options.eps = cast_option<Real>(eps, "eps");
        options.maxfun = maxfun;
        options.maxiter = maxiter;
        options.locally_biased = locally_biased;
        options.f_min = cast_option<Real>(f_min, "f_min");
        options.f_min_rtol = cast_option<Real>(f_min_rtol, "f_min_rtol");
        options.vol_tol = cast_option<Real>(vol_tol, "vol_tol");
        options.len_tol = cast_option<Real>(len_tol, "len_tol");
        return minimize<Real>(
            std::move(func), lower, upper, std::move(args),
            options, std::move(callback));
    };
    return single ? run(float{}) : run(double{});
}

}  // namespace

PYBIND11_MODULE(_direct, module, py::mod_gil_not_used()) {
    module.def(
        "minimize", &minimize_dispatch,
        py::arg("func"), py::arg("lower"), py::arg("upper"),
        py::arg("args") = py::tuple(), py::arg("eps") = 1e-4,
        py::arg("maxfun") = 1000, py::arg("maxiter") = 1000,
        py::arg("locally_biased") = true, py::arg("f_min") = -INFINITY,
        py::arg("f_min_rtol") = 1e-4, py::arg("vol_tol") = 1e-16,
        py::arg("len_tol") = 1e-6, py::arg("callback") = py::none(),
        "C++ DIRECT implementation.\n\n"
        "Float32 bounds select single-precision arithmetic; other bounds\n"
        "are converted to float64. Storage grows dynamically without an\n"
        "artificial memory cap."
    );
}
