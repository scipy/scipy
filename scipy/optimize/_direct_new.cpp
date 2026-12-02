#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <algorithm>
#include <cmath>
#include <cstdint>
#include <exception>
#include <limits>
#include <map>
#include <memory>
#include <numeric>
#include <string>
#include <vector>

namespace py = pybind11;

namespace {

// Depths differ by at most one: level = n*minimum + number of shorter sides.
struct Depths {
    int* level;
    std::uint64_t* shorter;

    bool is_shorter(std::size_t axis) const {
        return (shorter[axis / 64] & (std::uint64_t{1} << (axis % 64))) != 0;
    }

    void split(std::size_t axis, std::size_t n) const {
        shorter[axis / 64] |= std::uint64_t{1} << (axis % 64);
        ++*level;
        if (*level % n == 0) {
            std::fill_n(shorter, (n + 63) / 64, std::uint64_t{0});
        }
    }
};

struct Rectangle {
    Depths depth;
    double value;
};

struct Rectangles {
    static constexpr std::size_t chunk_size = 256;

    struct Point {
        std::size_t parent;
        std::size_t axis;
        double coordinate;
    };

    struct Chunk {
        std::unique_ptr<Point[]> points;
        std::unique_ptr<int[]> levels;
        std::unique_ptr<std::uint64_t[]> shorter;
    };

    explicit Rectangles(std::size_t dimension)
        : dimension(dimension), mask_words((dimension + 63) / 64) {}

    std::size_t dimension;
    std::size_t mask_words;
    std::vector<Chunk> chunks;
    std::vector<double> values;

    std::size_t size() const {
        return values.size();
    }

    Rectangle operator[](std::size_t index) const {
        const auto& chunk = chunks[index / chunk_size];
        return {
            {
                chunk.levels.get() + index % chunk_size,
                chunk.shorter.get() + (index % chunk_size) * mask_words,
            },
            values[index],
        };
    }

    std::size_t append(Point point, Depths depth, double value) {
        const std::size_t index = size();
        if (index % chunk_size == 0) {
            // Chunked storage keeps depth views valid as rectangles are added.
            chunks.push_back({
                std::make_unique<Point[]>(chunk_size),
                std::make_unique<int[]>(chunk_size),
                std::make_unique<std::uint64_t[]>(chunk_size * mask_words),
            });
        }
        values.push_back(value);
        const auto rectangle = (*this)[index];
        chunks[index / chunk_size].points[index % chunk_size] = point;
        *rectangle.depth.level = *depth.level;
        std::copy_n(depth.shorter, mask_words, rectangle.depth.shorter);
        return index;
    }

    void center(std::size_t index, std::vector<double>& result,
                std::vector<std::uint64_t>& seen) const {
        std::fill(result.begin(), result.end(), 0.5);
        std::fill(seen.begin(), seen.end(), std::uint64_t{0});
        std::size_t remaining = dimension;
        // Center histories are immutable, unlike rectangle depths. Copy the
        // most recent saved coordinate to preserve its exact sampled bits.
        while (index != 2 * dimension && remaining != 0) {
            const auto& point = chunks[index / chunk_size].points[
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
};

struct SplitPair {
    std::size_t axis;
    std::size_t plus_index;
};

struct EvaluationContext {
    py::object func;
    py::tuple args;
    py::object callback;
    std::exception_ptr exception;
    std::vector<double> last_point;  // Legacy callbacks see the last sampled x.
};

py::array_t<double> owned_array(const std::vector<double>& values) {
    py::array_t<double> result(values.size());
    std::copy(values.begin(), values.end(), result.mutable_data());
    return result;
}

double evaluate(EvaluationContext& context, const std::vector<double>& point) {
    context.last_point = point;
    py::array_t<double> x = owned_array(point);
    py::tuple call_args(context.args.size() + 1);
    call_args[0] = std::move(x);
    for (py::ssize_t i = 0; i < context.args.size(); ++i) {
        call_args[i + 1] = context.args[i];
    }

    PyObject* result = PyObject_CallObject(context.func.ptr(), call_args.ptr());
    if (result == nullptr) {
        throw py::error_already_set();
    }
    return py::reinterpret_steal<py::object>(result).cast<double>();
}

int get_level(const Rectangle& rectangle, int n, bool locally_biased) {
    const int level = *rectangle.depth.level;
    return locally_biased ? level / n : level;
}

using LevelLists = std::map<int, std::vector<std::size_t>>;
constexpr std::size_t max_selected_rectangles = 5000;

std::size_t insert_sorted_after(
    std::vector<std::size_t>& list,
    const Rectangles& rectangles,
    std::size_t index,
    std::size_t start)
{
    auto position = std::find(list.begin(), list.end(), start);
    while (position + 1 != list.end()) {
        if (rectangles[index].value
            < rectangles[*(position + 1)].value) {
            const std::size_t predecessor = *position;
            list.insert(position + 1, index);
            return predecessor;
        }
        ++position;
    }
    const std::size_t predecessor = *position;
    list.push_back(index);
    return predecessor;
}

void insert_pair(
    LevelLists& level_lists,
    const Rectangles& rectangles,
    std::size_t plus_index,
    std::size_t minus_index,
    bool locally_biased)
{
    const int level = get_level(
        rectangles[plus_index], rectangles.dimension, locally_biased);
    auto& list = level_lists[level];
    const double plus_value = rectangles[plus_index].value;
    const double minus_value = rectangles[minus_index].value;
    if (list.empty()) {
        if (minus_value < plus_value) {
            list = {minus_index, plus_index};
        } else {
            list = {plus_index, minus_index};
        }
        return;
    }

    const std::size_t head = list.front();
    const double head_value = rectangles[head].value;
    std::size_t position = head;
    if (minus_value < plus_value) {
        if (minus_value < head_value) {
            if (plus_value < head_value) {
                list.insert(list.begin(), {minus_index, plus_index});
            } else {
                list.insert(list.begin(), minus_index);
                insert_sorted_after(list, rectangles, plus_index, head);
            }
        } else {
            position = insert_sorted_after(
                list, rectangles, minus_index, position);
            insert_sorted_after(list, rectangles, plus_index, position);
        }
    } else if (plus_value < head_value) {
        if (head_value < minus_value) {
            list.insert(list.begin(), plus_index);
            insert_sorted_after(list, rectangles, minus_index, head);
        } else {
            list.insert(list.begin(), {plus_index, minus_index});
        }
    } else {
        position = insert_sorted_after(
            list, rectangles, plus_index, position);
        insert_sorted_after(list, rectangles, minus_index, position);
    }
}

void insert_rectangle(
    LevelLists& level_lists,
    const Rectangles& rectangles,
    std::size_t index,
    bool locally_biased)
{
    const int level = get_level(
        rectangles[index], rectangles.dimension, locally_biased);
    auto& list = level_lists[level];
    if (list.empty()) {
        list.push_back(index);
    } else if (rectangles[index].value < rectangles[list.front()].value) {
        list.insert(list.begin(), index);
    } else {
        insert_sorted_after(list, rectangles, index, list.front());
    }
}

void remove_rectangle(
    LevelLists& level_lists,
    const Rectangles& rectangles,
    std::size_t index,
    bool locally_biased)
{
    const int level = get_level(
        rectangles[index], rectangles.dimension, locally_biased);
    auto level_it = level_lists.find(level);
    auto& list = level_it->second;
    const auto position = std::find(list.begin(), list.end(), index);
    list.erase(position);
    if (list.empty()) {
        level_lists.erase(level_it);
    }
}

struct DirectScales {
    std::vector<double> thirds{1.0};
    double denominator = 1.0;

    double third(int level) {
        while (static_cast<int>(thirds.size()) <= level) {
            denominator *= 3.0;
            thirds.push_back(1.0 / denominator);
        }
        return thirds[static_cast<std::size_t>(level)];
    }

    double length(int level, int n) {
        if (level < 0) {
            return std::numeric_limits<double>::quiet_NaN();
        }
        const int k = level / n;
        const int j = level % n;
        double denominator = 1.0;
        for (int i = 0; i < k; ++i) {
            denominator *= 3.0;
        }
        const double weight =
            std::sqrt(n - j + static_cast<double>(j) / 9.0) * 0.5;
        return weight / denominator;
    }
};

std::vector<std::size_t> potentially_optimal(
    const Rectangles& rectangles,
    const LevelLists& level_lists,
    double eps,
    bool locally_biased,
    DirectScales& scales)
{
    const int n = static_cast<int>(rectangles.dimension);
    const auto scale = [&scales, locally_biased, n](int level) {
        return locally_biased
            ? scales.third(level)
            : scales.length(level, n);
    };
    double minimum = std::numeric_limits<double>::infinity();
    for (double value : rectangles.values) {
        minimum = std::min(minimum, value);
    }

    std::vector<std::pair<int, std::size_t>> candidates;
    candidates.reserve(level_lists.size());
    for (const auto& [level, list] : level_lists) {
        candidates.emplace_back(level, list.front());
    }
    std::vector<bool> is_selected(candidates.size(), true);
    for (std::size_t j = candidates.size(); j-- > 0;) {
        const auto [candidate_level, candidate_index] = candidates[j];
        const auto& candidate = rectangles[candidate_index];
        const double candidate_third = scale(candidate_level);
        double lower_slope = std::numeric_limits<double>::infinity();
        double greater_slope = 0.0;

        for (std::size_t i = 0; i < j; ++i) {
            const auto [other_level, other_index] = candidates[i];
            const double slope =
                (rectangles[other_index].value - candidate.value)
                / (scale(other_level) - candidate_third);
            if (slope <= 0.0) {
                is_selected[j] = false;
                break;
            }
            lower_slope = std::min(lower_slope, slope);
        }
        if (!is_selected[j]) {
            continue;
        }
        for (std::size_t i = j + 1; i < candidates.size(); ++i) {
            if (!is_selected[i]) {
                continue;
            }
            const auto [other_level, other_index] = candidates[i];
            const double slope =
                (rectangles[other_index].value - candidate.value)
                / (scale(other_level) - candidate_third);
            if (slope <= 0.0) {
                is_selected[j] = false;
                break;
            }
            greater_slope = std::max(greater_slope, slope);
        }
        if (!is_selected[j]) {
            continue;
        }
        if (greater_slope <= lower_slope) {
            const double threshold = std::min(
                minimum - eps * std::abs(minimum), minimum);
            if (candidate.value - lower_slope * candidate_third > threshold) {
                is_selected[j] = false;
            }
        }
        // The legacy implementation skips this rejection when logfile is null.
    }

    std::vector<std::size_t> selected;
    for (std::size_t i = 0; i < candidates.size(); ++i) {
        if (is_selected[i]) {
            selected.push_back(candidates[i].second);
        }
    }
    if (!locally_biased) {
        const std::size_t n_selected = selected.size();
        for (std::size_t i = 0; i < n_selected; ++i) {
            const std::size_t anchor = selected[i];
            const int level = get_level(rectangles[anchor], n, false);
            const auto& level_rectangles = level_lists.at(level);
            for (std::size_t j = 1; j < level_rectangles.size(); ++j) {
                const std::size_t index = level_rectangles[j];
                if (rectangles[index].value - rectangles[anchor].value
                    > 1e-13) {
                    break;
                }
                selected.push_back(index);
            }
        }
    }
    return selected;
}

void divide_depths(
    Depths center_depth,
    const Rectangles& rectangles,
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
                std::min(rectangles.values[a_index],
                         rectangles.values[a_index + 1]);
            const double b_value =
                std::min(rectangles.values[b_index],
                         rectangles.values[b_index + 1]);
            return a_value < b_value;
        });

    for (std::size_t j = 0; j < sorted_axes.size(); ++j) {
        const std::size_t dimension = pairs[sorted_axes[j]].axis;
        center_depth.split(dimension, rectangles.dimension);
        for (std::size_t i = j; i < sorted_axes.size(); ++i) {
            const std::size_t index = pairs[sorted_axes[i]].plus_index;
            rectangles[index].depth.split(dimension, rectangles.dimension);
            rectangles[index + 1].depth.split(dimension, rectangles.dimension);
        }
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
    py::object callback)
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
    if (eps < 0 || !std::isfinite(eps)
        || f_min_rtol < 0 || f_min_rtol > 1
        || vol_tol < 0 || vol_tol > 1
        || len_tol < 0 || len_tol > 1
        || std::isnan(f_min)) {
        throw py::value_error("invalid DIRECT tolerance");
    }

    EvaluationContext context{func, std::move(args), callback, nullptr, {}};
    std::vector<double> center(static_cast<std::size_t>(n), 0.5);
    Rectangles rectangles(static_cast<std::size_t>(n));
    int center_level = 0;
    std::vector<std::uint64_t> center_mask(rectangles.mask_words, 0);
    std::vector<std::uint64_t> seen(rectangles.mask_words, 0);
    Depths center_depth{&center_level, center_mask.data()};
    std::vector<double> plus(static_cast<std::size_t>(n));
    std::vector<double> minus(static_cast<std::size_t>(n));
    std::vector<double> physical(static_cast<std::size_t>(n));
    std::vector<SplitPair> pairs;
    pairs.reserve(static_cast<std::size_t>(n));
    std::vector<std::size_t> sorted_axes;
    sorted_axes.reserve(static_cast<std::size_t>(n));
    LevelLists level_lists;
    DirectScales scales;
    double best_value = std::numeric_limits<double>::infinity();
    std::vector<double> best_point = center;
    std::size_t best_index = 2 * static_cast<std::size_t>(n);
    int nfev = 0;
    int nit = 0;

    auto result_point = [&](const std::vector<double>& point) {
        std::vector<double> result(static_cast<std::size_t>(n));
        for (py::ssize_t i = 0; i < n; ++i) {
            const double range = upper.data()[i] - lower.data()[i];
            const double scaled_lower = lower.data()[i] / range;
            result[static_cast<std::size_t>(i)] =
                point[static_cast<std::size_t>(i)] * range
                + range * scaled_lower;
        }
        return result;
    };
    auto sample = [&](const double* point) {
        for (py::ssize_t i = 0; i < n; ++i) {
            const double range = upper.data()[i] - lower.data()[i];
            const double scaled_lower = lower.data()[i] / range;
            physical[static_cast<std::size_t>(i)] =
                (point[i] + scaled_lower) * range;
        }
        double value = evaluate(context, physical);
        ++nfev;
        if (value < best_value) {
            best_value = value;
            std::copy_n(point, n, best_point.begin());
            // The initial center is stored after its 2*n sampled neighbors.
            best_index = nfev == 1 ? 2 * n
                : nfev <= 2 * n + 1 ? nfev - 2 : nfev - 1;
        }
        return value;
    };

    auto sample_pair = [&](std::size_t parent_index, Depths parent_depth,
                           std::size_t axis, double delta) {
        std::copy(center.begin(), center.end(), plus.begin());
        std::copy(center.begin(), center.end(), minus.begin());
        plus[axis] += delta;
        minus[axis] -= delta;
        const double plus_value = sample(plus.data());
        const std::size_t index = rectangles.append(
            {parent_index, axis, plus[axis]}, parent_depth, plus_value);
        const double minus_value = sample(minus.data());
        rectangles.append(
            {parent_index, axis, minus[axis]}, parent_depth, minus_value);
        pairs.push_back({axis, index});
    };

    const double initial_value = sample(center.data());
    for (py::ssize_t i = 0; i < n; ++i) {
        sample_pair(2 * static_cast<std::size_t>(n), center_depth, i, 1.0 / 3.0);
    }
    divide_depths(center_depth, rectangles, pairs, sorted_axes);
    for (const auto& pair : pairs) {
        insert_pair(level_lists, rectangles, pair.plus_index,
                    pair.plus_index + 1, locally_biased);
    }
    const std::size_t center_index = rectangles.append(
        {2 * static_cast<std::size_t>(n), 0, 0.5}, center_depth, initial_value);
    insert_rectangle(level_lists, rectangles, center_index, locally_biased);

    int status = 2;
    for (nit = 2; nit < maxiter; ++nit) {
        if (context.exception) {
            std::rethrow_exception(context.exception);
        }

        const auto selected = potentially_optimal(
            rectangles, level_lists, eps, locally_biased, scales);
        if (selected.size() > max_selected_rectangles) {
            status = -6;
            break;
        }
        for (std::size_t index : selected) {
            const Rectangle parent = rectangles[index];
            remove_rectangle(
                level_lists, rectangles, index, locally_biased);
            const int min_depth = get_level(parent, n, true);
            const double delta = scales.third(min_depth + 1);
            rectangles.center(index, center, seen);
            pairs.clear();
            for (py::ssize_t axis = 0; axis < n; ++axis) {
                if (!parent.depth.is_shorter(static_cast<std::size_t>(axis))) {
                    sample_pair(index, parent.depth, axis, delta);
                }
            }
            divide_depths(parent.depth, rectangles, pairs, sorted_axes);
            for (const auto& pair : pairs) {
                insert_pair(level_lists, rectangles, pair.plus_index,
                            pair.plus_index + 1, locally_biased);
            }
            insert_rectangle(level_lists, rectangles, index, locally_biased);
            if (context.exception) {
                break;
            }
        }

        const auto& best = rectangles[best_index];
        const double volume = scales.third(get_level(best, n, false));
        if (vol_tol > 0 && volume <= vol_tol) {
            status = 4;
            break;
        }
        const double length =
            locally_biased
                ? scales.third(get_level(best, n, true))
                : scales.length(get_level(best, n, false), n);
        if (len_tol > 0 && length <= len_tol) {
            status = 5;
            break;
        }
        const double denominator = f_min == 0.0 ? 1.0 : std::abs(f_min);
        if (std::isfinite(f_min)
            && (best_value - f_min) / denominator <= f_min_rtol) {
            status = 3;
            break;
        }
        if (nfev > maxfun) {
            status = 1;
            break;
        }

        if (!callback.is_none()) {
            try {
                py::array_t<double> x = owned_array(context.last_point);
                callback(x);
            } catch (...) {
                context.exception = std::current_exception();
            }
        }
        if (context.exception) {
            std::rethrow_exception(context.exception);
        }
    }

    std::string message;
    if (status == 1) {
        message = "Number of function evaluations done is larger than maxfun="
            + std::to_string(maxfun);
    } else if (status == 2) {
        message = "Number of iterations is larger than maxiter="
            + std::to_string(maxiter);
    } else if (status == 3) {
        message = "The best function value found is within a relative error="
            + py::str(py::float_(f_min_rtol)).cast<std::string>()
            + " of the (known) global optimum f_min";
    } else if (status == 4) {
        message = "The volume of the hyperrectangle containing the lowest "
            "function value found is below vol_tol="
            + py::str(py::float_(vol_tol)).cast<std::string>();
    } else if (status == 5) {
        message = "The side length measure of the hyperrectangle containing "
            "the lowest function value found is below len_tol="
            + py::str(py::float_(len_tol)).cast<std::string>();
    } else if (status == -6) {
        message = "Maximum number of levels has been reached.";
    }

    py::dict result;
    result["x"] = owned_array(result_point(best_point));
    result["fun"] = best_value;
    result["status"] = status;
    result["success"] = status > 2;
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
        "Experimental C++ DIRECT implementation."
    );
}
