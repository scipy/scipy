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
#include <vector>

namespace py = pybind11;

namespace {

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
        return (shorter_[axis / 64] & (std::uint64_t{1} << (axis % 64))) != 0;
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
        shorter_[axis / 64] |= std::uint64_t{1} << (axis % 64);
        ++*level_;
        if (*level_ % n == 0) {
            std::fill_n(shorter_, (n + 63) / 64, std::uint64_t{0});
        }
    }

private:
    int* level_;
    std::uint64_t* shorter_;
};

class RectangleStore {
public:
    struct Point {
        std::size_t parent;
        std::size_t axis;
        double coordinate;
    };

    explicit RectangleStore(std::size_t dimension)
        : dimension_(dimension), mask_words_((dimension + 63) / 64) {}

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

    double value(std::size_t index) const {
        return values_[index];
    }

    double minimum_value() const {
        return minimum_value_;
    }

    DepthView depth(std::size_t index) const {
        const auto& chunk = chunks_[index / chunk_size];
        return {
            chunk.levels.get() + index % chunk_size,
            chunk.shorter.get() + (index % chunk_size) * mask_words_,
        };
    }

    MutableDepthView mutable_depth(std::size_t index) {
        auto& chunk = chunks_[index / chunk_size];
        return {
            chunk.levels.get() + index % chunk_size,
            chunk.shorter.get() + (index % chunk_size) * mask_words_,
        };
    }

    std::size_t append(Point point, DepthView depth, double value) {
        const std::size_t index = size();
        if (index % chunk_size == 0) {
            // Chunked storage keeps depth views valid as rectangles are added.
            chunks_.push_back({
                std::make_unique<Point[]>(chunk_size),
                std::make_unique<int[]>(chunk_size),
                std::make_unique<std::uint64_t[]>(chunk_size * mask_words_),
            });
        }
        values_.push_back(value);
        minimum_value_ = std::min(minimum_value_, value);
        chunks_[index / chunk_size].points[index % chunk_size] = point;
        mutable_depth(index).assign(depth, mask_words_);
        return index;
    }

    void center(std::size_t index, std::vector<double>& result,
                std::vector<std::uint64_t>& seen) const {
        std::fill(result.begin(), result.end(), 0.5);
        std::fill(seen.begin(), seen.end(), std::uint64_t{0});
        std::size_t remaining = dimension_;
        // Center histories are immutable, unlike rectangle depths. Copy the
        // most recent saved coordinate to preserve its exact sampled bits.
        while (index != initial_center_index() && remaining != 0) {
            const auto& point = chunks_[index / chunk_size].points[
                index % chunk_size];
            const std::uint64_t bit = std::uint64_t{1} << (point.axis % 64);
            auto& word = seen[point.axis / 64];
            if ((word & bit) == 0) {
                result[point.axis] = point.coordinate;
                word |= bit;
                --remaining;
            }
            index = point.parent;
        }
    }

private:
    static constexpr std::size_t chunk_size = 256;

    struct Chunk {
        std::unique_ptr<Point[]> points;
        std::unique_ptr<int[]> levels;
        std::unique_ptr<std::uint64_t[]> shorter;
    };

    std::size_t dimension_;
    std::size_t mask_words_;
    std::vector<Chunk> chunks_;
    std::vector<double> values_;
    double minimum_value_ = std::numeric_limits<double>::infinity();
};

struct SplitPair {
    std::size_t axis;
    std::size_t plus_index;
};

py::array_t<double> owned_array(const std::vector<double>& values) {
    py::array_t<double> result(values.size());
    std::copy(values.begin(), values.end(), result.mutable_data());
    return result;
}

struct EvaluationContext {
    py::object func;
    py::tuple args;
    py::object callback;
    std::vector<double> last_point;  // Legacy callbacks see the last sampled x.

    double evaluate(const py::array_t<double>& point) {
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
        return py::reinterpret_steal<py::object>(result).cast<double>();
    }

    void invoke_callback() const {
        if (!callback.is_none()) {
            callback(owned_array(last_point));
        }
    }
};

struct DirectScales {
    explicit DirectScales(int dimension) : dimension(dimension) {}

    int dimension;
    std::vector<double> thirds{1.0};
    std::vector<double> lengths;
    double denominator = 1.0;
    double length_denominator = 1.0;

    double third(int level) {
        while (static_cast<int>(thirds.size()) <= level) {
            denominator *= 3.0;
            thirds.push_back(1.0 / denominator);
        }
        return thirds[static_cast<std::size_t>(level)];
    }

    double length(int level) {
        if (level < 0) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        while (static_cast<int>(lengths.size()) <= level) {
            const int cached_level = static_cast<int>(lengths.size());
            const int j = cached_level % dimension;
            if (cached_level != 0 && j == 0) {
                length_denominator *= 3.0;
            }
            const double weight =
                std::sqrt(dimension - j + static_cast<double>(j) / 9.0) * 0.5;
            lengths.push_back(weight / length_denominator);
        }
        return lengths[static_cast<std::size_t>(level)];
    }
};

class LevelIndex {
public:
    LevelIndex(const RectangleStore& rectangles, bool locally_biased)
        : rectangles_(rectangles), locally_biased_(locally_biased) {}

    void insert(std::size_t index);
    void insert_pair(std::size_t plus_index);
    void erase(std::size_t index);
    bool empty() const {
        return levels_.empty();
    }
    const std::vector<std::size_t>& select(double eps, DirectScales& scales);

private:
    struct Candidate {
        std::size_t index;
        double size;
    };

    int level(std::size_t index) const {
        const auto depth = rectangles_.depth(index);
        return locally_biased_
            ? depth.minimum(rectangles_.dimension()) : depth.level();
    }

    std::size_t insert_sorted_after(
        std::vector<std::size_t>& list, std::size_t index, std::size_t start);

    const RectangleStore& rectangles_;
    bool locally_biased_;
    std::map<int, std::vector<std::size_t>> levels_;
    std::vector<Candidate> candidates_;
    std::vector<bool> is_selected_;
    std::vector<std::size_t> selected_;
};

std::size_t LevelIndex::insert_sorted_after(
    std::vector<std::size_t>& list,
    std::size_t index,
    std::size_t start)
{
    auto position = std::find(list.begin(), list.end(), start);
    const double value = rectangles_.value(index);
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

void LevelIndex::insert_pair(std::size_t plus_index)
{
    const std::size_t minus_index = plus_index + 1;
    auto& list = levels_[level(plus_index)];
    const double plus_value = rectangles_.value(plus_index);
    const double minus_value = rectangles_.value(minus_index);
    if (list.empty()) {
        if (minus_value < plus_value) {
            list = {minus_index, plus_index};
        } else {
            list = {plus_index, minus_index};
        }
        return;
    }

    const std::size_t head = list.front();
    const double head_value = rectangles_.value(head);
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

void LevelIndex::insert(std::size_t index)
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

void LevelIndex::erase(std::size_t index)
{
    auto level_it = levels_.find(level(index));
    auto& list = level_it->second;
    const auto position = std::find(list.begin(), list.end(), index);
    list.erase(position);
    if (list.empty()) {
        levels_.erase(level_it);
    }
}

const std::vector<std::size_t>& LevelIndex::select(
    double eps,
    DirectScales& scales)
{
    const double minimum = rectangles_.minimum_value();

    candidates_.clear();
    candidates_.reserve(levels_.size());
    for (const auto& [level, list] : levels_) {
        const double size = locally_biased_
            ? scales.third(level) : scales.length(level);
        candidates_.push_back({list.front(), size});
    }
    is_selected_.assign(candidates_.size(), true);
    for (std::size_t j = candidates_.size(); j-- > 0;) {
        const auto [candidate_index, candidate_size] = candidates_[j];
        const double candidate_value = rectangles_.value(candidate_index);
        double lower_slope = std::numeric_limits<double>::infinity();
        double greater_slope = 0.0;

        for (std::size_t i = 0; i < j; ++i) {
            const auto [other_index, other_size] = candidates_[i];
            const double slope =
                (rectangles_.value(other_index) - candidate_value)
                / (other_size - candidate_size);
            if (slope <= 0.0) {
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
            const double slope =
                (rectangles_.value(other_index) - candidate_value)
                / (other_size - candidate_size);
            if (slope <= 0.0) {
                is_selected_[j] = false;
                break;
            }
            greater_slope = std::max(greater_slope, slope);
        }
        if (!is_selected_[j]) {
            continue;
        }
        if (greater_slope <= lower_slope) {
            const double threshold = std::min(
                minimum - eps * std::abs(minimum), minimum);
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
        const std::size_t n_selected = selected_.size();
        for (std::size_t i = 0; i < n_selected; ++i) {
            const std::size_t anchor = selected_[i];
            const auto& level_rectangles = levels_.at(level(anchor));
            for (std::size_t j = 1; j < level_rectangles.size(); ++j) {
                const std::size_t index = level_rectangles[j];
                if (rectangles_.value(index) - rectangles_.value(anchor)
                    > 1e-13) {
                    break;
                }
                selected_.push_back(index);
            }
        }
    }
    return selected_;
}

void divide_depths(
    MutableDepthView center_depth,
    RectangleStore& rectangles,
    const std::vector<SplitPair>& pairs,
    std::vector<std::size_t>& sorted_axes)
{
    sorted_axes.resize(pairs.size());
    std::iota(sorted_axes.begin(), sorted_axes.end(), 0);
    std::stable_sort(
        sorted_axes.begin(), sorted_axes.end(),
        [&pairs, &rectangles](std::size_t a, std::size_t b) {
            const std::size_t a_index = pairs[a].plus_index;
            const std::size_t b_index = pairs[b].plus_index;
            const double a_value =
                std::min(rectangles.value(a_index),
                         rectangles.value(a_index + 1));
            const double b_value =
                std::min(rectangles.value(b_index),
                         rectangles.value(b_index + 1));
            return a_value < b_value;
        });

    for (std::size_t axis_index : sorted_axes) {
        const auto& pair = pairs[axis_index];
        center_depth.split(pair.axis, rectangles.dimension());
        rectangles.mutable_depth(pair.plus_index).assign(
            center_depth, rectangles.mask_words());
        rectangles.mutable_depth(pair.plus_index + 1).assign(
            center_depth, rectangles.mask_words());
    }
}

py::dict minimize(
    py::object func,
    py::array_t<double, py::array::c_style | py::array::forcecast> lower,
    py::array_t<double, py::array::c_style | py::array::forcecast> upper,
    py::tuple args,
    double eps,
    int maxfun,
    int maxiter,
    py::object locally_biased_arg,
    double f_min,
    double f_min_rtol,
    double vol_tol,
    double len_tol,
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

    EvaluationContext context{
        std::move(func), std::move(args), std::move(callback), {},
    };
    std::vector<double> center(static_cast<std::size_t>(n), 0.5);
    RectangleStore rectangles(static_cast<std::size_t>(n));
    int center_level = 0;
    std::vector<std::uint64_t> center_mask(rectangles.mask_words(), 0);
    std::vector<std::uint64_t> seen(rectangles.mask_words(), 0);
    MutableDepthView center_depth{&center_level, center_mask.data()};
    std::vector<SplitPair> pairs;
    pairs.reserve(static_cast<std::size_t>(n));
    std::vector<std::size_t> sorted_axes;
    sorted_axes.reserve(static_cast<std::size_t>(n));
    LevelIndex levels(rectangles, locally_biased);
    DirectScales scales(static_cast<int>(n));
    double best_value = std::numeric_limits<double>::infinity();
    std::vector<double> best_point(static_cast<std::size_t>(n));
    const std::size_t initial_center_index = rectangles.initial_center_index();
    std::size_t best_index = initial_center_index;
    int nfev = 0;
    int nit = 0;

    auto physical_coordinate = [&](std::size_t axis, double coordinate) {
        const double range = upper.data()[axis] - lower.data()[axis];
        const double scaled_lower = lower.data()[axis] / range;
        return (coordinate + scaled_lower) * range;
    };

    auto can_refine_axis = [&](std::size_t axis, double delta) {
        const double coordinate = center[axis];
        const double physical = physical_coordinate(axis, coordinate);
        const double plus = coordinate + delta;
        const double minus = coordinate - delta;
        // Descendant centers can move beyond the immediate sample pair,
        // up to the side's half-width, before physical rounding collapses.
        const double half_width = 1.5 * delta;
        return (plus != coordinate || minus != coordinate)
            && (physical_coordinate(axis, coordinate + half_width) != physical
                || physical_coordinate(axis, coordinate - half_width)
                    != physical);
    };

    auto sample = [&](const double* point) {
        py::array_t<double> physical(n);
        double* physical_data = physical.mutable_data();
        for (py::ssize_t i = 0; i < n; ++i) {
            physical_data[i] = physical_coordinate(i, point[i]);
        }
        double value = context.evaluate(physical);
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
                           std::size_t axis, double delta, double parent_value) {
        const double coordinate = center[axis];
        const double physical = physical_coordinate(axis, coordinate);
        const bool collapsed =
            physical_coordinate(axis, coordinate + delta) == physical
            && physical_coordinate(axis, coordinate - delta) == physical;
        center[axis] = coordinate + delta;
        const double plus_value = collapsed ? parent_value : sample(center.data());
        const std::size_t index = rectangles.append(
            {parent_index, axis, center[axis]}, parent_depth, plus_value);
        center[axis] = coordinate - delta;
        const double minus_value = collapsed ? parent_value : sample(center.data());
        rectangles.append(
            {parent_index, axis, center[axis]}, parent_depth, minus_value);
        center[axis] = coordinate;
        pairs.push_back({axis, index});
    };

    const double initial_value = sample(center.data());
    for (py::ssize_t i = 0; i < n; ++i) {
        sample_pair(
            initial_center_index, center_depth, i, 1.0 / 3.0, initial_value);
    }
    divide_depths(center_depth, rectangles, pairs, sorted_axes);
    for (const auto& pair : pairs) {
        levels.insert_pair(pair.plus_index);
    }
    const std::size_t center_index = rectangles.append(
        {initial_center_index, 0, 0.5}, center_depth, initial_value);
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
            const double delta = scales.third(min_depth + 1);
            rectangles.center(index, center, seen);
            bool can_refine = false;
            for (py::ssize_t axis = 0; axis < n; ++axis) {
                const double axis_delta = parent_depth.is_shorter(axis)
                    ? scales.third(min_depth + 2) : delta;
                if (can_refine_axis(axis, axis_delta)) {
                    can_refine = true;
                    break;
                }
            }
            if (!can_refine) {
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

        const auto best_depth = rectangles.depth(best_index);
        const double volume = scales.third(best_depth.level());
        if (vol_tol > 0 && volume <= vol_tol) {
            status = Termination::volume_tolerance;
            break;
        }
        const double length =
            locally_biased
                ? scales.third(best_depth.minimum(n))
                : scales.length(best_depth.level());
        if (len_tol > 0 && length <= len_tol) {
            status = Termination::length_tolerance;
            break;
        }
        const double denominator = f_min == 0.0 ? 1.0 : std::abs(f_min);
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

}  // namespace

PYBIND11_MODULE(_direct_new, module) {
    module.def(
        "minimize", &minimize,
        py::arg("func"), py::arg("lower"), py::arg("upper"),
        py::arg("args") = py::tuple(), py::arg("eps") = 1e-4,
        py::arg("maxfun") = 1000, py::arg("maxiter") = 1000,
        py::arg("locally_biased") = true, py::arg("f_min") = -INFINITY,
        py::arg("f_min_rtol") = 1e-4, py::arg("vol_tol") = 1e-16,
        py::arg("len_tol") = 1e-6, py::arg("callback") = py::none(),
        py::arg("maxdiv") = 5000,
        "Experimental C++ DIRECT implementation.\n\n"
        "maxdiv is the maximum number of rectangles selected for division per\n"
        "iteration (positive integer, default 5000). Exceeding it returns\n"
        "status -6 before any rectangles in that iteration are divided.\n"
        "Increasing maxdiv can increase runtime and memory usage. Storage\n"
        "grows dynamically without an artificial memory cap."
    );
}
