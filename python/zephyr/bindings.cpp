#include <pybind11/pybind11.h>

namespace py = pybind11;

void bind_geom(py::module_& m_geom);

PYBIND11_MODULE(zeppy, m) {
    m.doc() = "Zephyr root module";

    auto m_geom = m.def_submodule("geom");
    bind_geom(m_geom);
}