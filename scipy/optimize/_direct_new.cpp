#include <pybind11/numpy.h>
#include <pybind11/pybind11.h>

#include <algorithm>
#include <cmath>
#include <exception>
#include <limits>
#include <map>
#include <numeric>
#include <string>
#include <vector>

namespace py = pybind11;

namespace {

struct Rectangle {
    std::vector<double> center;
    std::vector<int> depth;
    double value;
};

struct SplitPair {
    std::size_t axis;
    std::vector<double> plus;
    std::vector<double> minus;
    double plus_value;
    double minus_value;
    std::vector<int> depth;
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

int get_level(const Rectangle& rectangle, bool locally_biased) {
    const int n = static_cast<int>(rectangle.depth.size());
    if (locally_biased) {
        return *std::min_element(rectangle.depth.begin(), rectangle.depth.end());
    }

    const int first_depth = rectangle.depth[0];
    int min_depth = first_depth;
    int first_depth_count = 1;
    for (int i = 1; i < n; ++i) {
        const int depth = rectangle.depth[static_cast<std::size_t>(i)];
        min_depth = std::min(min_depth, depth);
        first_depth_count += depth == first_depth;
    }
    if (min_depth == first_depth) {
        return min_depth * n + n - first_depth_count;
    }
    return min_depth * n + first_depth_count;
}

using LevelLists = std::map<int, std::vector<std::size_t>>;
constexpr std::size_t max_selected_rectangles = 5000;

std::size_t insert_sorted_after(
    std::vector<std::size_t>& list,
    const std::vector<Rectangle>& rectangles,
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
    const std::vector<Rectangle>& rectangles,
    std::size_t plus_index,
    std::size_t minus_index,
    bool locally_biased)
{
    const int level = get_level(rectangles[plus_index], locally_biased);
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

void append_pair(
    std::vector<Rectangle>& rectangles,
    LevelLists& level_lists,
    SplitPair& pair,
    bool locally_biased)
{
    const std::size_t plus_index = rectangles.size();
    rectangles.push_back({
        std::move(pair.plus), pair.depth, pair.plus_value,
    });
    const std::size_t minus_index = rectangles.size();
    rectangles.push_back({
        std::move(pair.minus), pair.depth, pair.minus_value,
    });
    insert_pair(
        level_lists, rectangles, plus_index, minus_index, locally_biased);
}

void insert_rectangle(
    LevelLists& level_lists,
    const std::vector<Rectangle>& rectangles,
    std::size_t index,
    bool locally_biased)
{
    const int level = get_level(rectangles[index], locally_biased);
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
    const std::vector<Rectangle>& rectangles,
    std::size_t index,
    bool locally_biased)
{
    const int level = get_level(rectangles[index], locally_biased);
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
    const std::vector<Rectangle>& rectangles,
    const LevelLists& level_lists,
    double eps,
    bool locally_biased,
    DirectScales& scales)
{
    const int n = static_cast<int>(rectangles.front().depth.size());
    const auto scale = [&scales, locally_biased, n](int level) {
        return locally_biased
            ? scales.third(level)
            : scales.length(level, n);
    };
    double minimum = std::numeric_limits<double>::infinity();
    for (const auto& rectangle : rectangles) {
        minimum = std::min(minimum, rectangle.value);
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
            const int level = get_level(rectangles[anchor], false);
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
    std::vector<int>& center_depth,
    std::vector<SplitPair>& pairs,
    int current_depth)
{
    std::vector<std::size_t> sorted_axes(pairs.size());
    std::iota(sorted_axes.begin(), sorted_axes.end(), 0);
    std::stable_sort(
        sorted_axes.begin(), sorted_axes.end(),
        [&pairs](std::size_t a, std::size_t b) {
            const double a_value =
                std::min(pairs[a].plus_value, pairs[a].minus_value);
            const double b_value =
                std::min(pairs[b].plus_value, pairs[b].minus_value);
            return a_value < b_value;
        });

    for (std::size_t j = 0; j < sorted_axes.size(); ++j) {
        const std::size_t dimension = pairs[sorted_axes[j]].axis;
        center_depth[dimension] = current_depth + 1;
        for (std::size_t i = j; i < sorted_axes.size(); ++i) {
            pairs[sorted_axes[i]].depth[dimension] = current_depth + 1;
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
    std::vector<int> initial_depth(static_cast<std::size_t>(n), 0);
    std::vector<Rectangle> rectangles;
    LevelLists level_lists;
    DirectScales scales;
    double best_value = std::numeric_limits<double>::infinity();
    std::vector<double> best_point = center;
    std::size_t best_index = 2 * static_cast<std::size_t>(n);
    int nfev = 0;
    int nit = 0;

    auto physical_point = [&](const std::vector<double>& point) {
        std::vector<double> result(static_cast<std::size_t>(n));
        for (py::ssize_t i = 0; i < n; ++i) {
            const double range = upper.data()[i] - lower.data()[i];
            const double scaled_lower = lower.data()[i] / range;
            result[static_cast<std::size_t>(i)] =
                (point[static_cast<std::size_t>(i)] + scaled_lower) * range;
        }
        return result;
    };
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
    auto sample = [&](const std::vector<double>& point) {
        double value = evaluate(context, physical_point(point));
        ++nfev;
        if (value < best_value) {
            best_value = value;
            best_point = point;
            // The initial center is stored after its 2*n sampled neighbors.
            best_index = nfev == 1 ? 2 * n
                : nfev <= 2 * n + 1 ? nfev - 2 : nfev - 1;
        }
        return value;
    };

    const double initial_value = sample(center);
    std::vector<SplitPair> initial_pairs;
    for (py::ssize_t i = 0; i < n; ++i) {
        std::vector<double> plus = center;
        std::vector<double> minus = center;
        plus[static_cast<std::size_t>(i)] += 1.0 / 3.0;
        minus[static_cast<std::size_t>(i)] -= 1.0 / 3.0;
        const double plus_value = sample(plus);
        const double minus_value = sample(minus);
        initial_pairs.push_back({
            static_cast<std::size_t>(i), std::move(plus), std::move(minus),
            plus_value, minus_value, initial_depth,
        });
    }
    std::vector<int> center_depth = initial_depth;
    divide_depths(center_depth, initial_pairs, 0);
    for (auto& pair : initial_pairs) {
        append_pair(rectangles, level_lists, pair, locally_biased);
    }
    const std::size_t center_index = rectangles.size();
    rectangles.push_back({
        center, center_depth, initial_value,
    });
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
            const int min_depth = *std::min_element(
                parent.depth.begin(), parent.depth.end());
            const double delta = scales.third(min_depth + 1);
            std::vector<std::size_t> axes;
            for (py::ssize_t axis = 0; axis < n; ++axis) {
                if (parent.depth[static_cast<std::size_t>(axis)] == min_depth) {
                    axes.push_back(static_cast<std::size_t>(axis));
                }
            }

            std::vector<SplitPair> pairs;
            pairs.reserve(axes.size());
            for (std::size_t axis : axes) {
                std::vector<double> plus = parent.center;
                std::vector<double> minus = parent.center;
                plus[axis] += delta;
                minus[axis] -= delta;
                const double plus_value = sample(plus);
                const double minus_value = sample(minus);
                pairs.push_back({
                    axis, std::move(plus), std::move(minus),
                    plus_value, minus_value, parent.depth,
                });
            }
            rectangles[index].depth = parent.depth;
            divide_depths(rectangles[index].depth, pairs, min_depth);
            for (auto& pair : pairs) {
                append_pair(rectangles, level_lists, pair, locally_biased);
            }
            insert_rectangle(level_lists, rectangles, index, locally_biased);
            if (context.exception) {
                break;
            }
        }

        const auto& best = rectangles[best_index];
        const double volume = scales.third(get_level(best, false));
        if (vol_tol > 0 && volume <= vol_tol) {
            status = 4;
            break;
        }
        const double length =
            locally_biased
                ? scales.third(get_level(best, true))
                : scales.length(get_level(best, false), n);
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
