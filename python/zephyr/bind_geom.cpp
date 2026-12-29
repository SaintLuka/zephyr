#include <pybind11/pybind11.h>
#include <pybind11/stl.h>

#include <zephyr/geom/generator/generator.h>
#include <zephyr/geom/generator/base_node.h>

#include <zephyr/geom/generator/curve/plane.h>
#include <zephyr/geom/generator/curve/circle.h>
#include <zephyr/geom/generator/block_structured.h>

namespace py = pybind11;

using namespace zephyr::geom;
using namespace zephyr::geom::generator;

void bind_geom(py::module_& m_geom) {

    // ------------------------------ zephyr.geom -----------------------------

    m_geom.doc() = "geom doc";

    py::enum_<Boundary>(m_geom, "Boundary", py::arithmetic())
        .value("UNDEFINED", Boundary::UNDEFINED)
        .value("INNER",     Boundary::INNER)
        .value("ZOE",       Boundary::ZOE)
        .value("WALL",      Boundary::WALL)
        .value("PERIODIC",  Boundary::PERIODIC)
        .value("FUNCTION",  Boundary::FUNCTION);


    // ------------------------- zephyr.geom.generator ------------------------
    
    auto m_gen = m_geom.def_submodule("generator");

    m_gen.doc() = "generator doc";

    // Basic generators

    py::class_<Generator, Generator::Ptr>(m_gen, "Generator")
        .def_property_readonly("name", &Generator::name);


    // Curves

    py::class_<Curve, Curve::Ptr> give_me_a_name(m_gen, "Curve");

    py::class_<Plane, Plane::Ptr, Curve>(m_gen, "Plane")
        .def(py::init([](BaseNode::Ref v1, BaseNode::Ref v2) -> Plane::Ptr {
            return Plane::create(v1, v2);
        }));

    py::class_<Circle, Circle::Ptr, Curve>(m_gen, "Circle")
        .def(py::init([](double r0, double xc, double yc) -> Circle::Ptr {
                return Circle::create(r0, Vector3d{xc, yc, 0.0});
            }), py::arg("r0"), py::arg("xc"), py::arg("yc")
        )
        .def_property("boundary",
            [](Circle& self) -> Boundary { return self.boundary(); },
            [](Circle& self, Boundary& bc) { self.set_boundary(bc); }
        );


    // BlockStructured

    py::class_<BaseNode, BaseNode::Ptr>(m_gen, "BaseNode")
        .def(py::init([](double x, double y, bool fixed) -> BaseNode::Ptr {
                return BaseNode::create(x, y, fixed);
            }),
            py::arg("x"), py::arg("y"),
            py::arg("fixed") = false)
        .def_property("fixed", &BaseNode::fixed, &BaseNode::set_fixed);

    py::class_<BlockStructured, BlockStructured::Ptr, Generator>(m_gen, "BlockStructured")
        .def(py::init<>())
        .def("__iadd__", [](BlockStructured& self, const py::list& vs) -> BlockStructured& {
            if (py::len(vs) != 4) {
                throw std::runtime_error("Block consists of 4 nodes");
            }
            std::array<BaseNode::Ptr, 4> nodes{};
            for (int i = 0; i < 4; ++i) {
                nodes[i] = vs[i].cast<BaseNode::Ptr>();
            }
            self.operator+=(nodes);
            return self;
        })
        .def("set_boundary", [](BlockStructured& self, const py::list& vs, Boundary bc) {
            std::vector<BaseNode::Ptr> nodes(py::len(vs));
            for (int i = 0; i < py::len(vs); ++i) {
                nodes[i] = vs[i].cast<BaseNode::Ptr>();
            }
            self.set_boundary(nodes, bc);
        })
        .def("set_boundary", [](BlockStructured& self, const py::list& vs, Curve::Ref curve) {
            std::vector<BaseNode::Ptr> nodes(py::len(vs));
            for (int i = 0; i < py::len(vs); ++i) {
                nodes[i] = vs[i].cast<BaseNode::Ptr>();
            }
            self.set_boundary(nodes, curve);
        })
        .def("optimize",
            [](BlockStructured& self, int steps, int N, double eps, bool cache) {
                self.optimize({.steps = steps, .N = N, .eps = eps, .cache = cache});
            },
            py::arg("steps") = 2,
            py::arg("N") = 5,
            py::arg("eps") = 1.0e-4,
            py::arg("cache") = true
        )
        .def("set_size", [](BlockStructured& self, const std::vector<BaseNode::Ptr>& nodes, int size) {
            self.set_size(nodes, size);
        })
        .def("outlines", [](BlockStructured& self) -> py::list {
            py::list out;
            for (int i = 0; i < self.n_blocks(); ++i) {
                py::list xs, ys;
                for (int k: {0, 1, 3, 2, 0}) {
                    xs.append(self[i].base_nodes()[k]->x());
                    ys.append(self[i].base_nodes()[k]->y());
                }
                py::tuple t = py::make_tuple(xs, ys);
                out.append(t);
            }
            return out;
        })
        .def("centers", [](BlockStructured& self) -> py::tuple {
            py::list xs, ys;
            for (int i = 0; i < self.n_blocks(); ++i) {
                double x = self[i].center().x();
                double y = self[i].center().y();
                xs.append(x);
                ys.append(y);
            }
            return py::make_tuple(xs, ys);
        })
        .def("base_nodes", [](BlockStructured& self) -> py::tuple {
            std::set<BaseNode::Ptr> nodes;
            for (int i = 0; i < self.n_blocks(); ++i) {
                for (int k = 0; k < 4; ++k) {
                    nodes.insert(self[i].base_node(k));
                }
            }
            py::list xs, ys;
            for (const auto& node: nodes) {
                xs.append(node->x());
                ys.append(node->y());
            }
            return py::make_tuple(xs, ys);
        });
}