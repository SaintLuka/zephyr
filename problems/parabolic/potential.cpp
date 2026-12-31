#include <cmath>
#include <zephyr/geom/generator/rectangle.h>
#include <zephyr/mesh/mesh.h>
#include <zephyr/io/pvd_file.h>
#include <zephyr/utils/threads.h>
#include <zephyr/utils/stopwatch.h>
#include <zephyr/math/sle/iterative.h>

using namespace zephyr::geom;
using namespace zephyr::mesh;
using namespace zephyr::math::iterative;
using namespace zephyr::io;
using generator::Rectangle;
using zephyr::utils::Stopwatch;
using zephyr::utils::threads;

constexpr bool axial = true;
constexpr double r1 = 1.0, r2 = 2.0;
constexpr double q = 100.0, r0 = 100.0;

template <class Point>
double exact_solution(const Point& p) {
	double r = std::hypot(p.x(), p.y());
	double b2 = axial ? q / 3 * ((std::pow(r2, 3) - std::pow(r1, 3)) / r2 + std::pow(r2, 2) / 2 + std::pow(r1, 3) / r2) : q / 4 * (r2 * r2 + 2 * (r2 * r2 - r1 * r1) * std::log(r0 / r2) - 2 * r1 * r1 * std::log(r2));
	double b1 = axial ? b2 - q * r1 * r1 / 2 : q / 4 * ((r2 * r2 - r1 * r1) * (1 + 2 * std::log(r0 / r2)) + 2 * r1 * r1 * std::log(r1 / r2));
	if (r < r1) {
		return b1;
	} else if (r < r2) {
		return axial ? -q * r * r / 6 - q * std::pow(r1, 3) / 3 / r + b2 : -q * r * r / 4 + q * r1 * r1 * std::log(r) / 2 + b2;
	} else {
		return axial ? q * (std::pow(r2, 3) - std::pow(r1, 3)) / 3 / r : q * (r2 * r2 - r1 * r1) / 2 * std::log(r0 / r);
	}
}

double func(const Cell& cell) {
  	double r = std::hypot(cell.x(), cell.y());
	return r < r1 ? 0.0 : r < r2 ? q : 0.0;
}

operator_t OpL = [](const Cell& cell, Storable<double> u) {
	Vector3d cell_c = cell.center();

	double res = 0.0;
    for (auto face: cell.faces()) {
    	if (!face.is_boundary()) {
    		Vector3d face_n = face.normal();
    		Vector3d neib_c = face.neib_center();
    		double coef = face.area(axial) / (neib_c - cell_c).norm();
    		double proj = face_n.dot(neib_c - cell_c) / (neib_c - cell_c).norm();
    		res += (cell[u] - face.neib(u)) * coef * proj;
    	} else {
    		if (face.flag() == Boundary::ZOE) continue;
    		Vector3d face_c = face.center();
    		double coef = face.area(axial) / (face_c - cell_c).norm();
    		res += cell[u] * coef;
    	}
    }
    return res;
};

rhs_t RHS = [](const Cell& cell) {
	Vector3d cell_c = cell.center();

  	double res = func(cell) * cell.volume(axial);
  	for (auto face : cell.faces()) {
  		if (face.is_boundary()) {
  			if (face.flag() == Boundary::ZOE) continue;
  			Vector3d face_c = face.center();
    		double coef = face.area(axial) / (face_c - cell_c).norm();
    		res += exact_solution(face) * coef;
  		}
  	}
    return res;
};

void set_flags(Mesh &mesh, Storable<double> u, operator_t OpL, bool criterion = false) {
    if (!mesh.adaptive()) { return; }

    // Пороги (относительный и абсолютный) на разбиение
    const double rxi = 5.0e-2, axi = 1.0e-3;

    mesh.for_each([&](Cell cell) {
        cell.set_flag(-1);

		double crit_cur = criterion ? OpL(cell, u) : cell[u];
        double split = std::max(rxi * std::abs(crit_cur), axi);

        for (auto face: cell.faces()) {
            if (face.is_boundary()) {
                continue;
            }
            double crit_neib = criterion ? OpL(face.neib(), u) : face.neib(u);

            // Большой перепад температуры
            if (std::abs(crit_cur - crit_neib) > split) {
                cell.set_flag(1);
                break;
            }

            // Пороги минимум в два раза меньше
            if (std::abs(crit_cur - crit_neib) > 0.4 * split) {
                cell.set_flag(0);
            }
        }
    });
}

int main() {
  	// Многопоточность
	threads::on();

    // Создание сетки
	double L = 4.0, H = 4.0;
	Rectangle gen(-L, L, 0.0, H);  // [x_min, x_max, y_min, y_max]
    gen.set_nx(400);
    gen.set_boundaries({.left=Boundary::WALL, .right=Boundary::WALL,
                        .bottom=Boundary::ZOE, .top=Boundary::WALL});
    gen.set_axial(axial);
    Mesh mesh(gen);

    // Переменные для хранения на сетке
    Storable<double> u_cur = mesh.add<double>("u_cur");

    // Файл для записи
    PvdFile pvd("poisson", "output");

	// Переменные для хранения на файле
	pvd.variables.add_cell_data("u_approx", u_cur);
	pvd.variables += {"u_orig", [&](Cell& cell) -> double {return exact_solution(cell);}};
	pvd.variables += {"u_diff", [&](Cell& cell) -> double {return std::abs(cell[u_cur] - exact_solution(cell));}};

	// Точное и начальное (нулевое) значение
	mesh.for_each(
		[&](Cell cell) {
			cell[u_cur] = 0.0;
		}
	);

	// Замер скорости
	Stopwatch elapsed;

	// Гиперпарметры
	options_t opts{
		.max_iters = 3000,
		.atol = 1.0e-6,
		.rtol = 1.0e-6,
		.use_initial = true
	};
	int n_iters = 3; // количество адаптаций сетки
	constexpr bool criterion = true; //Критерий адаптации: считать разность температур или разность лапласианов

	mesh.set_max_level(3);
	Distributor distr;
	distr.merge = [&](const Children &children, Cell &parent) {
  		double sum = 0.0;
  		for (auto child: children) {
    		sum += child[u_cur] * child.volume(axial);
  		}
  		parent[u_cur] = sum / parent.volume(axial);
	};
	distr.split = [&](const Cell &parent, Children &children) {
  		for (auto child: children) {
    		child[u_cur] = parent[u_cur];
  		}
	};
	mesh.set_distributor(distr);


    // Решатель
    elapsed.resume();
    for (int i = 0; i < n_iters; i++) {
    	bicgstab(mesh, u_cur, OpL, RHS, opts);
    	set_flags(mesh, u_cur, OpL, criterion);
    	mesh.refine();
    }
    bicgstab(mesh, u_cur, OpL, RHS, opts);
	elapsed.stop();

	double err = mesh.max([&](Cell cell) -> double { return std::abs(cell[u_cur] - exact_solution(cell)); });
	std::cout << "Max error: " << err << std::endl;

    std::cout << "Elapsed time: " << elapsed.extended_time()
              << " ( " << elapsed.milliseconds() << " ms)" << std::endl;

    pvd.save(mesh, 1);
    return 0;
}