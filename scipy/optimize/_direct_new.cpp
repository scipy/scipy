#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <string>
#include <type_traits>
#include <vector>

namespace py = pybind11;

namespace {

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
    division_limit = -6,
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

template <typename T>
class RectangleStore {
public:
    // A child changes one coordinate; retain that change and its parent only.
    struct Point {
        std::size_t parent;
        std::size_t axis;
        T coordinate;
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

    T value(std::size_t index) const {
        return values_[index];
    }

    T minimum_value() const {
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

    std::size_t append(Point point, DepthView depth, T value) {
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

    void center(std::size_t index, std::vector<T>& result,
                std::vector<std::uint64_t>& seen) const {
        std::fill(result.begin(), result.end(), T(0.5));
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
    std::vector<T> values_;
    T minimum_value_ = std::numeric_limits<T>::infinity();
};

struct SplitPair {
    std::size_t axis;
    std::size_t plus_index;
};

template <typename T>
py::array_t<T> owned_array(const std::vector<T>& values) {
    py::array_t<T> result(values.size());
    std::copy(values.begin(), values.end(), result.mutable_data());
    return result;
}

template <typename T>
struct EvaluationContext {
    py::object func;
    py::tuple args;
    py::object callback;
    std::vector<T> last_point;  // Legacy callbacks see the last sampled x.
    py::object scalar_type = py::none();

    T evaluate(const py::array_t<T>& point) {
        // The objective may mutate its input; preserve the sampled coordinates.
        last_point.assign(point.data(), point.data() + point.size());
        py::tuple call_args(args.size() + 1);
        call_args[0] = point;
        for (py::ssize_t i = 0; i < args.size(); ++i) {
            call_args[i + 1] = args[i];
        }

        PyObject* result = PyObject_CallObject(func.ptr(), call_args.ptr());
        if (result == nullptr) {
            throw py::error_already_set();
        }
        const auto value = py::reinterpret_steal<py::object>(result);
        if constexpr (std::is_same_v<T, float>) {
            if (py::isinstance(value, scalar_type)) {
                return value.cast<T>();
            }
            if (py::isinstance<py::array>(value)) {
                const auto array = py::reinterpret_borrow<py::array>(value);
                if (array.ndim() == 0 && array.dtype().is(py::dtype::of<T>())) {
                    return value.cast<T>();
                }
            }
            throw py::value_error(
                "With dtype=float32, the objective must return a float32 scalar "
                "or a zero-dimensional float32 array.");
        } else {
            return value.cast<T>();
        }
    }

    void invoke_callback() const {
        if (!callback.is_none()) {
            callback(owned_array(last_point));
        }
    }
};

// Cache geometric scales shared by rectangles at the same depth.
template <typename T>
struct DirectScales {
    explicit DirectScales(int dimension) : dimension(dimension) {}

    int dimension;
    std::vector<T> thirds{T(1)};
    std::vector<T> lengths;
    T denominator = T(1);
    T length_denominator = T(1);

    T third(int level) {
        while (static_cast<int>(thirds.size()) <= level) {
            if constexpr (std::is_same_v<T, float>) {
                // Avoid denominator overflow while the reciprocal is still nonzero.
                thirds.push_back(thirds.back() / T(3));
            } else {
                // Preserve legacy float64 rounding by growing the denominator.
                denominator *= T(3);
                thirds.push_back(T(1) / denominator);
            }
        }
        return thirds[static_cast<std::size_t>(level)];
    }

    T length(int level) {
        if (level < 0) {
            return std::numeric_limits<T>::quiet_NaN();
        }
        while (static_cast<int>(lengths.size()) <= level) {
            const int cached_level = static_cast<int>(lengths.size());
            const int j = cached_level % dimension;
            // j sides are shorter by a factor of three; measure the half-diagonal.
            const T weight =
                std::sqrt(T(dimension - j) + T(j) / T(9)) * T(0.5);
            if constexpr (std::is_same_v<T, float>) {
                lengths.push_back(weight * third(cached_level / dimension));
            } else {
                if (cached_level != 0 && j == 0) {
                    length_denominator *= T(3);
                }
                lengths.push_back(weight / length_denominator);
            }
        }
        return lengths[static_cast<std::size_t>(level)];
    }
};

// Ordered size groups avoid scanning all rectangles during selection.
// Within each group, retain the legacy objective and tie ordering.
template <typename T>
class LevelIndex {
public:
    LevelIndex(const RectangleStore<T>& rectangles, bool locally_biased)
        : rectangles_(rectangles), locally_biased_(locally_biased) {}

    void insert(std::size_t index);
    void insert_pair(std::size_t plus_index);
    void erase(std::size_t index);
    bool empty() const {
        return levels_.empty();
    }
    const std::vector<std::size_t>& select(T eps, DirectScales<T>& scales);

private:
    struct Candidate {
        std::size_t index;
        T size;
    };

    int level(std::size_t index) const {
        const auto depth = rectangles_.depth(index);
        return locally_biased_
            ? depth.minimum(rectangles_.dimension()) : depth.level();
    }

    std::size_t insert_sorted_after(
        std::vector<std::size_t>& list, std::size_t index, std::size_t start);

    const RectangleStore<T>& rectangles_;
    bool locally_biased_;
    std::map<int, std::vector<std::size_t>> levels_;
    // Reuse selection scratch to avoid repeated allocations across iterations.
    std::vector<Candidate> candidates_;
    std::vector<bool> is_selected_;
    std::vector<std::size_t> selected_;
};

template <typename T>
std::size_t LevelIndex<T>::insert_sorted_after(
    std::vector<std::size_t>& list,
    std::size_t index,
    std::size_t start)
{
    auto position = std::find(list.begin(), list.end(), start);
    const T value = rectangles_.value(index);
    while (position + 1 != list.end()) {
        if (value < rectangles_.value(*(position + 1))) {
            break;
        }
        ++position;
    }
    const std::size_t predecessor = *position;
    list.insert(position + 1, index);
    return predecessor;
}

template <typename T>
void LevelIndex<T>::insert_pair(std::size_t plus_index)
{
    const std::size_t minus_index = plus_index + 1;
    auto& list = levels_[level(plus_index)];
    const T plus_value = rectangles_.value(plus_index);
    const T minus_value = rectangles_.value(minus_index);
    if (list.empty()) {
        if (minus_value < plus_value) {
            list = {minus_index, plus_index};
        } else {
            list = {plus_index, minus_index};
        }
        return;
    }

    const std::size_t head = list.front();
    const T head_value = rectangles_.value(head);
    std::size_t position = head;
    if (minus_value < plus_value) {
        if (minus_value < head_value) {
            if (plus_value < head_value) {
                list.insert(list.begin(), {minus_index, plus_index});
            } else {
                list.insert(list.begin(), minus_index);
                insert_sorted_after(list, plus_index, head);
            }
        } else {
            position = insert_sorted_after(
                list, minus_index, position);
            insert_sorted_after(list, plus_index, position);
        }
    } else if (plus_value < head_value) {
        if (head_value < minus_value) {
            list.insert(list.begin(), plus_index);
            insert_sorted_after(list, minus_index, head);
        } else {
            list.insert(list.begin(), {plus_index, minus_index});
        }
    } else {
        position = insert_sorted_after(
            list, plus_index, position);
        insert_sorted_after(list, minus_index, position);
    }
}

template <typename T>
void LevelIndex<T>::insert(std::size_t index)
{
    auto& list = levels_[level(index)];
    if (list.empty()) {
        list.push_back(index);
    } else if (rectangles_.value(index) < rectangles_.value(list.front())) {
        list.insert(list.begin(), index);
    } else {
        insert_sorted_after(list, index, list.front());
    }
}

template <typename T>
void LevelIndex<T>::erase(std::size_t index)
{
    auto level_it = levels_.find(level(index));
    auto& list = level_it->second;
    const auto position = std::find(list.begin(), list.end(), index);
    list.erase(position);
    if (list.empty()) {
        levels_.erase(level_it);
    }
}

template <typename T>
const std::vector<std::size_t>& LevelIndex<T>::select(
    T eps,
    DirectScales<T>& scales)
{
    const T minimum = rectangles_.minimum_value();
    const T threshold = std::min(minimum - eps * std::abs(minimum), minimum);

    candidates_.clear();
    candidates_.reserve(levels_.size());
    // Only the best rectangle at each size enters the initial selection.
    for (const auto& [level, list] : levels_) {
        const T size = locally_biased_
            ? scales.third(level) : scales.length(level);
        candidates_.push_back({list.front(), size});
    }
    is_selected_.assign(candidates_.size(), true);
    // Bound feasible Lipschitz slopes against larger and smaller rectangles.
    for (std::size_t j = candidates_.size(); j-- > 0;) {
        const auto [candidate_index, candidate_size] = candidates_[j];
        const T candidate_value = rectangles_.value(candidate_index);
        T lower_slope = std::numeric_limits<T>::infinity();
        T greater_slope = T(0);

        for (std::size_t i = 0; i < j; ++i) {
            const auto [other_index, other_size] = candidates_[i];
            const T slope =
                (rectangles_.value(other_index) - candidate_value)
                / (other_size - candidate_size);
            if (slope <= T(0)) {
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
            const T slope =
                (rectangles_.value(other_index) - candidate_value)
                / (other_size - candidate_size);
            if (slope <= T(0)) {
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
        }
        // Compatibility with DIRsubrout.c: commenting out fprintf made
        // `goto L60` conditional on `if (logfile)`. With SciPy's null logfile,
        // candidates with greater_slope > lower_slope are not rejected.
        // The intended rejection below would change evaluation traces:
        // else {
        //     is_selected_[j] = false;
        // }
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
                    > T(legacy_tie_tolerance)) {
                    break;
                }
                selected_.push_back(index);
            }
        }
    }
    return selected_;
}

template <typename T>
void divide_depths(
    MutableDepthView center_depth,
    RectangleStore<T>& rectangles,
    const std::vector<SplitPair>& pairs,
    std::vector<std::size_t>& sorted_axes)
{
    sorted_axes.resize(pairs.size());
    std::iota(sorted_axes.begin(), sorted_axes.end(), 0);
    // Split promising axes first; equal values retain their sampling order.
    std::stable_sort(
        sorted_axes.begin(), sorted_axes.end(),
        [&pairs, &rectangles](std::size_t a, std::size_t b) {
            const std::size_t a_index = pairs[a].plus_index;
            const std::size_t b_index = pairs[b].plus_index;
            const T a_value =
                std::min(rectangles.value(a_index),
                         rectangles.value(a_index + 1));
            const T b_value =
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

template <typename T>
py::dict minimize(
    py::object func,
    py::array_t<T, py::array::c_style | py::array::forcecast> lower,
    py::array_t<T, py::array::c_style | py::array::forcecast> upper,
    py::tuple args,
    T eps,
    int maxfun,
    int maxiter,
    py::object locally_biased_arg,
    T f_min,
    T f_min_rtol,
    T vol_tol,
    T len_tol,
    py::object callback,
    int maxdiv)
{
    if (!PyCallable_Check(func.ptr())) {
        throw py::type_error("func must be callable");
    }
    if (!callback.is_none() && !PyCallable_Check(callback.ptr())) {
        throw py::type_error("callback must be callable");
    }
    if (!PyBool_Check(locally_biased_arg.ptr())) {
        throw py::value_error("locally_biased must be True or False.");
    }
    const bool locally_biased = locally_biased_arg.cast<bool>();
    if (lower.ndim() != 1 || upper.ndim() != 1
        || lower.shape(0) != upper.shape(0)) {
        throw py::value_error(
            "lower and upper bounds must be 1-D arrays of equal length");
    }
    const py::ssize_t n = lower.shape(0);
    if (n == 0) {
        throw py::value_error("DIRECT requires at least one dimension, got 0");
    }
    for (py::ssize_t i = 0; i < n; ++i) {
        if (!(lower.data()[i] < upper.data()[i])
            || !std::isfinite(lower.data()[i])
            || !std::isfinite(upper.data()[i])) {
            throw py::value_error("bounds must be finite and satisfy lower < upper");
        }
        if constexpr (std::is_same_v<T, float>) {
            const T range = upper.data()[i] - lower.data()[i];
            if (!std::isfinite(range)
                || !std::isfinite(lower.data()[i] / range)) {
                throw py::value_error(
                    "bounds normalization cannot be represented in float32");
            }
        }
    }
    if (maxfun < 1 || maxiter < 1) {
        throw py::value_error("maxfun and maxiter must be positive");
    }
    if (maxdiv < 1) {
        throw py::value_error("maxdiv must be positive");
    }
    if (eps < 0 || !std::isfinite(eps)
        || f_min_rtol < 0 || f_min_rtol > 1
        || vol_tol < 0 || vol_tol > 1
        || len_tol < 0 || len_tol > 1
        || std::isnan(f_min)) {
        throw py::value_error("invalid DIRECT tolerance");
    }

    EvaluationContext<T> context{
        std::move(func), std::move(args), std::move(callback), {},
    };
    if constexpr (std::is_same_v<T, float>) {
        context.scalar_type = py::dtype::of<T>().attr("type");
    }
    std::vector<T> center(static_cast<std::size_t>(n), T(0.5));
    RectangleStore<T> rectangles(static_cast<std::size_t>(n));
    int center_level = 0;
    std::vector<std::uint64_t> center_mask(rectangles.mask_words(), 0);
    std::vector<std::uint64_t> seen(rectangles.mask_words(), 0);
    MutableDepthView center_depth{&center_level, center_mask.data()};
    std::vector<SplitPair> pairs;
    pairs.reserve(static_cast<std::size_t>(n));
    std::vector<std::size_t> sorted_axes;
    sorted_axes.reserve(static_cast<std::size_t>(n));
    LevelIndex<T> levels(rectangles, locally_biased);
    DirectScales<T> scales(static_cast<int>(n));
    T best_value = std::numeric_limits<T>::infinity();
    std::vector<T> best_point(static_cast<std::size_t>(n));
    const std::size_t initial_center_index = rectangles.initial_center_index();
    std::size_t best_index = initial_center_index;
    int nfev = 0;
    int nit = 0;

    auto physical_coordinate = [&](std::size_t axis, T coordinate) {
        // Preserve the legacy affine-transform order for float64 trace parity.
        const T range = upper.data()[axis] - lower.data()[axis];
        const T scaled_lower = lower.data()[axis] / range;
        const T physical = (coordinate + scaled_lower) * range;
        if constexpr (std::is_same_v<T, float>) {
            if (!std::isfinite(physical)) {
                throw py::value_error(
                    "bounds transformation cannot be represented in float32");
            }
        }
        return physical;
    };

    auto can_refine_axis = [&](std::size_t axis, T delta) {
        const T coordinate = center[axis];
        const T physical = physical_coordinate(axis, coordinate);
        const T plus = coordinate + delta;
        const T minus = coordinate - delta;
        // Descendant centers can move beyond the immediate sample pair,
        // up to the side's half-width, before physical rounding collapses.
        const T half_width = T(1.5) * delta;
        return (plus != coordinate || minus != coordinate)
            && (physical_coordinate(axis, coordinate + half_width) != physical
                || physical_coordinate(axis, coordinate - half_width)
                    != physical);
    };

    auto sample = [&](const T* point) {
        // Owning arrays let the objective retain inputs without aliasing state.
        py::array_t<T> physical(n);
        T* physical_data = physical.mutable_data();
        for (py::ssize_t i = 0; i < n; ++i) {
            physical_data[i] = physical_coordinate(i, point[i]);
        }
        T value = context.evaluate(physical);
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

    auto sample_pair = [&](std::size_t parent_index, DepthView parent_depth,
                           std::size_t axis, T delta, T parent_value) {
        const T coordinate = center[axis];
        const T physical = physical_coordinate(axis, coordinate);
        const bool collapsed =
            physical_coordinate(axis, coordinate + delta) == physical
            && physical_coordinate(axis, coordinate - delta) == physical;
        const std::size_t plus_index = rectangles.size();
        // Reuse collapsed samples but keep child geometry for later refinement.
        for (int side = 0; side < 2; ++side) {
            center[axis] = side == 0 ? coordinate + delta : coordinate - delta;
            const T value = collapsed ? parent_value : sample(center.data());
            rectangles.append(
                {parent_index, axis, center[axis]}, parent_depth, value);
        }
        center[axis] = coordinate;
        pairs.push_back({axis, plus_index});
    };

    // Initialize the unit-cube center and the neighboring thirds on each axis.
    const T initial_value = sample(center.data());
    for (py::ssize_t i = 0; i < n; ++i) {
        sample_pair(
            initial_center_index, center_depth, i, T(1) / T(3), initial_value);
    }
    divide_depths(center_depth, rectangles, pairs, sorted_axes);
    for (const auto& pair : pairs) {
        levels.insert_pair(pair.plus_index);
    }
    const std::size_t center_index = rectangles.append(
        {initial_center_index, 0, T(0.5)}, center_depth, initial_value);
    levels.insert(center_index);

    Termination status = Termination::iteration_limit;
    for (nit = 2; nit < maxiter; ++nit) {
        const auto& selected = levels.select(eps, scales);
        if (selected.size() > static_cast<std::size_t>(maxdiv)) {
            status = Termination::division_limit;
            break;
        }
        for (std::size_t index : selected) {
            const auto parent_depth = rectangles.depth(index);
            levels.erase(index);
            const int min_depth = parent_depth.minimum(n);
            const T delta = scales.third(min_depth + 1);
            rectangles.center(index, center, seen);
            bool can_refine = false;
            for (py::ssize_t axis = 0; axis < n; ++axis) {
                const T axis_delta = parent_depth.is_shorter(axis)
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
                    sample_pair(
                        index, parent_depth, axis, delta, rectangles.value(index));
                }
            }
            divide_depths(
                rectangles.mutable_depth(index), rectangles, pairs, sorted_axes);
            for (const auto& pair : pairs) {
                levels.insert_pair(pair.plus_index);
            }
            levels.insert(index);
        }

        // Preserve legacy stopping priority and iteration-boundary budget checks.
        const auto best_depth = rectangles.depth(best_index);
        const T volume = scales.third(best_depth.level());
        if (vol_tol > 0 && volume <= vol_tol) {
            status = Termination::volume_tolerance;
            break;
        }
        const T length =
            locally_biased
                ? scales.third(best_depth.minimum(n))
                : scales.length(best_depth.level());
        if (len_tol > 0 && length <= len_tol) {
            status = Termination::length_tolerance;
            break;
        }
        const T denominator = f_min == T(0) ? T(1) : std::abs(f_min);
        if (std::isfinite(f_min)
            && (best_value - f_min) / denominator <= f_min_rtol) {
            status = Termination::target_reached;
            break;
        }
        if (nfev > maxfun) {
            status = Termination::evaluation_limit;
            break;
        }
        if (levels.empty()) {
            status = Termination::precision_limit;
            break;
        }

        context.invoke_callback();
    }

    std::string message;
    switch (status) {
    case Termination::evaluation_limit:
        message = "Number of function evaluations done is larger than maxfun="
            + std::to_string(maxfun);
        break;
    case Termination::iteration_limit:
        message = "Number of iterations is larger than maxiter="
            + std::to_string(maxiter);
        break;
    case Termination::target_reached:
        message = "The best function value found is within a relative error="
            + py::str(py::float_(f_min_rtol)).cast<std::string>()
            + " of the (known) global optimum f_min";
        break;
    case Termination::volume_tolerance:
        message = "The volume of the hyperrectangle containing the lowest "
            "function value found is below vol_tol="
            + py::str(py::float_(vol_tol)).cast<std::string>();
        break;
    case Termination::length_tolerance:
        message = "The side length measure of the hyperrectangle containing "
            "the lowest function value found is below len_tol="
            + py::str(py::float_(len_tol)).cast<std::string>();
        break;
    case Termination::division_limit:
        message = "Maximum number of levels has been reached.";
        break;
    case Termination::precision_limit:
        message = "No hyperrectangles can be refined further at "
            "floating-point precision.";
        break;
    }

    py::dict result;
    result["x"] = owned_array(best_point);
    result["fun"] = best_value;
    result["status"] = static_cast<int>(status);
    result["success"] = status == Termination::target_reached
        || status == Termination::volume_tolerance
        || status == Termination::length_tolerance;
    result["message"] = message;
    result["nfev"] = nfev;
    result["nit"] = nit;
    return result;
}

template <typename T>
T cast_option(double value, const char* name) {
    if (std::isfinite(value)
        && std::abs(value) > std::numeric_limits<T>::max()) {
        throw py::value_error(
            std::string(name) + " cannot be represented in float32");
    }
    const T converted = static_cast<T>(value);
    if (value != 0 && converted == T(0)) {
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
    py::object locally_biased,
    double f_min,
    double f_min_rtol,
    double vol_tol,
    double len_tol,
    py::object callback,
    int maxdiv)
{
    const bool single = lower.dtype().is(py::dtype::of<float>());
    if (single != upper.dtype().is(py::dtype::of<float>())) {
        throw py::type_error("lower and upper bounds must have matching dtypes");
    }
    auto run = [&](auto scalar) {
        using T = decltype(scalar);
        return minimize<T>(
            std::move(func), lower, upper, std::move(args),
            cast_option<T>(eps, "eps"), maxfun, maxiter,
            std::move(locally_biased), cast_option<T>(f_min, "f_min"),
            cast_option<T>(f_min_rtol, "f_min_rtol"),
            cast_option<T>(vol_tol, "vol_tol"),
            cast_option<T>(len_tol, "len_tol"), std::move(callback), maxdiv);
    };
    return single ? run(float{}) : run(double{});
}

}  // namespace

PYBIND11_MODULE(_direct_new, module) {
    module.def(
        "minimize", &minimize_dispatch,
        py::arg("func"), py::arg("lower"), py::arg("upper"),
        py::arg("args") = py::tuple(), py::arg("eps") = 1e-4,
        py::arg("maxfun") = 1000, py::arg("maxiter") = 1000,
        py::arg("locally_biased") = true, py::arg("f_min") = -INFINITY,
        py::arg("f_min_rtol") = 1e-4, py::arg("vol_tol") = 1e-16,
        py::arg("len_tol") = 1e-6, py::arg("callback") = py::none(),
        py::arg("maxdiv") = 5000,
        "Experimental C++ DIRECT implementation.\n\n"
        "Float32 bounds select single-precision arithmetic; other bounds\n"
        "are converted to float64.\n"
        "maxdiv is the maximum number of rectangles selected for division per\n"
        "iteration (positive integer, default 5000). Exceeding it returns\n"
        "status -6 before any rectangles in that iteration are divided.\n"
        "Increasing maxdiv can increase runtime and memory usage. Storage\n"
        "grows dynamically without an artificial memory cap."
    );
}
