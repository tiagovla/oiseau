// Copyright (C) 2026 Tiago V. L. Amorim (@tiagovla)
//
// This file is part of oiseau (https://github.com/tiagovla/oiseau)
//
// SPDX-License-Identifier: GPL-3.0-or-later

#pragma once

#include <nanobind/nanobind.h>
#include <nanobind/ndarray.h>
#include <nanobind/stl/array.h>
#include <nanobind/stl/string.h>
#include <nanobind/stl/vector.h>

#include <memory>
#include <utility>
#include <xtensor/containers/xarray.hpp>
#include <xtensor/core/xexpression.hpp>
#include <xtensor/core/xtensor_forward.hpp>

namespace py = nanobind;
using namespace py::literals;

namespace nanobind::detail {

/// Convert an xtensor expression to a NumPy array.
template <typename E>
  requires xt::is_xexpression<E>::value
struct type_caster<E> {
  /// Scalar type of the expression.
  using value_type = typename E::value_type;
  /// Owning array for the evaluated expression.
  using array_type = xt::xarray<value_type>;

  /// Expose the array as a NumPy ndarray.
  NB_TYPE_CASTER(array_type, const_name("numpy.ndarray"));
  /// Evaluate the expression for Python.
  static handle from_cpp(const E& expr, rv_policy, cleanup_list*) {
    auto data = std::make_unique<array_type>(expr);
    py::capsule owner(data.get(),
                      [](void* pointer) noexcept { delete static_cast<array_type*>(pointer); });
    auto* array = data.release();
    return py::ndarray<py::numpy, value_type>(array->data(), array->dimension(),
                                              array->shape().data(), owner)
        .cast()
        .release();
  }
};

}  // namespace nanobind::detail

namespace plt {

/// Manage the Python interpreter for plotting.
class ScopedInterpreter {
 public:
  NB_INLINE ScopedInterpreter() {
    // Register nanobind state in the calling binary as well as the plotting library.
    if (!py::register_module(initialize())) fail_initialization();
  }
  ~ScopedInterpreter();

  ScopedInterpreter(const ScopedInterpreter&) = delete;
  ScopedInterpreter& operator=(const ScopedInterpreter&) = delete;
  /// Transfer responsibility for interpreter shutdown.
  ScopedInterpreter(ScopedInterpreter&& other) noexcept
      : m_active(std::exchange(other.m_active, false)) {}

 private:
  static NB_EXPORT py::module_ initialize();
  [[noreturn]] static void fail_initialization();
  bool m_active = true;
};

inline auto plt() { return py::module_::import_("matplotlib.pyplot"); }

#define DEFINE_PYPLOT_FUNC(name)                           \
  template <typename... Args>                              \
  auto name(Args&&... args) {                              \
    return plt().attr(#name)(std::forward<Args>(args)...); \
  }

#define DEFINE_PYPLOT_FUNC_WRAPPED(WrapperClass, name)                   \
  template <typename... Args>                                            \
  WrapperClass name(Args&&... args) {                                    \
    return WrapperClass(plt().attr(#name)(std::forward<Args>(args)...)); \
  }

#define DEFINE_PY_CLASS_METHOD_AUTO(name)                  \
  template <typename... Args>                              \
  auto name(Args&&... args) {                              \
    return m_obj.attr(#name)(std::forward<Args>(args)...); \
  }

#define DEFINE_PY_CLASS_METHOD_WRAPPED(WrapperClass, name)               \
  template <typename... Args>                                            \
  WrapperClass name(Args&&... args) {                                    \
    return WrapperClass(m_obj.attr(#name)(std::forward<Args>(args)...)); \
  }

// --- Classes using the simplified macros ---

/// Matplotlib axes for a single subplot.
class NB_EXPORT AxesSubPlot {
 public:
  /// Wrap an existing Python axes object.
  explicit AxesSubPlot(py::object axes) : m_obj(std::move(axes)) {}

  /// Plot a set of points.
  DEFINE_PY_CLASS_METHOD_AUTO(scatter)
  /// Draw triangular mesh edges.
  DEFINE_PY_CLASS_METHOD_AUTO(triplot)
  /// Color a triangular mesh by scalar values.
  DEFINE_PY_CLASS_METHOD_AUTO(tripcolor)
  /// Plot lines or markers.
  DEFINE_PY_CLASS_METHOD_AUTO(plot)
  /// Draw a vector field with arrows.
  DEFINE_PY_CLASS_METHOD_AUTO(quiver)
  /// Place text at a data position.
  DEFINE_PY_CLASS_METHOD_AUTO(text)
  /// Label the x-axis.
  DEFINE_PY_CLASS_METHOD_AUTO(set_xlabel)
  /// Label the y-axis.
  DEFINE_PY_CLASS_METHOD_AUTO(set_ylabel)
  /// Label the z-axis.
  DEFINE_PY_CLASS_METHOD_AUTO(set_zlabel)
  /// Set the subplot title.
  DEFINE_PY_CLASS_METHOD_AUTO(set_title)
  /// Set the ratio of axis scales.
  DEFINE_PY_CLASS_METHOD_AUTO(set_aspect)
  /// Configure grid lines.
  DEFINE_PY_CLASS_METHOD_AUTO(grid)
  /// Display a legend.
  DEFINE_PY_CLASS_METHOD_AUTO(legend)
  /// Set the x-axis limits.
  DEFINE_PY_CLASS_METHOD_AUTO(set_xlim)
  /// Set the y-axis limits.
  DEFINE_PY_CLASS_METHOD_AUTO(set_ylim)
  /// Set the z-axis limits.
  DEFINE_PY_CLASS_METHOD_AUTO(set_zlim)

 private:
  py::object m_obj;
};

/// A Matplotlib figure containing one or more subplots.
class NB_EXPORT Figure {
 public:
  /// Wrap an existing Python figure.
  explicit Figure(py::object fig) : m_obj(std::move(fig)) {}

  /// Add a subplot and return its axes.
  DEFINE_PY_CLASS_METHOD_WRAPPED(AxesSubPlot, add_subplot)
  /// Write the figure to a file.
  DEFINE_PY_CLASS_METHOD_AUTO(savefig)
  /// Display the figure.
  DEFINE_PY_CLASS_METHOD_AUTO(show)

 private:
  py::object m_obj;
};

// --- Free functions using the simplified macros ---

DEFINE_PYPLOT_FUNC(scatter)
DEFINE_PYPLOT_FUNC(show)
DEFINE_PYPLOT_FUNC(plot)
DEFINE_PYPLOT_FUNC(xlabel)
DEFINE_PYPLOT_FUNC(ylabel)
DEFINE_PYPLOT_FUNC(title)
DEFINE_PYPLOT_FUNC(grid)
DEFINE_PYPLOT_FUNC(legend)
DEFINE_PYPLOT_FUNC(savefig)

DEFINE_PYPLOT_FUNC_WRAPPED(Figure, figure)

template <typename... Args>
std::pair<Figure, AxesSubPlot> subplots(Args&&... args) {
  auto res = py::cast<py::tuple>(plt().attr("subplots")(std::forward<Args>(args)...));
  return {Figure(res[0]), AxesSubPlot(res[1])};
}

// --- Undefine all macros ---

#undef DEFINE_PYPLOT_FUNC
#undef DEFINE_PYPLOT_FUNC_WRAPPED
#undef DEFINE_PY_CLASS_METHOD_AUTO
#undef DEFINE_PY_CLASS_METHOD_WRAPPED

}  // namespace plt
