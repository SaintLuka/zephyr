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

double left_x(const Cell& cell) {
    return 0.0;
}

double right_x(const Cell& cell) {
  	double y = cell.y();
    return std::sin(5) * std::cos(M_PI * std::pow(y, 2) / 2);
}

double left_y(const Cell& cell) {
  	double x = cell.x();
    return std::sin(5 * x);
}

double right_y(const Cell& cell) {
    double x = cell.x();
  	return -std::sin(5 * x);
}

double func(const Cell& cell) {
  	double x = cell.x();
    double y = cell.y();
    return std::sin(5 * x) * (
        (25 + std::pow(M_PI * y, 2)) * std::cos(M_PI * std::pow(y, 2) / 2) +
        M_PI * std::sin(M_PI * std::pow(y, 2) / 2)
    );
}

operator_t OpL = [](const Cell& cell, Storable<double> u) {
	Vector3d cell_c = cell.center();

	double res = 0.0;
    for (auto face: cell.faces()) {
    	if (face.is_boundary()) {
    		Vector3d face_c = face.center();
          	double coef = face.area() / (face_c - cell_c).norm();
    		res += cell[u] * coef;
    	} else {
    		Vector3d neib_c = face.neib_center();
          	double coef = face.area() / (neib_c - cell_c).norm();
    		res += (cell[u] - face.neib(u)) * coef;
    	}
    }
    return res;
};

rhs_t RHS = [](const Cell& cell) {
	constexpr double eps = 1.0e-3;

	Vector3d cell_c = cell.center();

    double res = func(cell) * cell.volume();
    for (auto face: cell.faces()) {
    	if (face.is_boundary()) {
    		Vector3d face_c = face.center();
    		Vector3d face_n = face.normal();
          	double coef = face.area() / (face_c - cell_c).norm();
    		if (face_n.x() < -eps) {
               	res += left_x(cell) * coef;
            } else if (face_n.x() > +eps) {
              	res += right_x(cell) * coef;
            } else if (face_n.y() < -eps) {
              	res += left_y(cell) * coef;
            } else if (face_n.y() > +eps) {
            	res += right_y(cell) * coef;
            }
    	}
	}
    return res;
};

double exact_solution(const Cell& cell) {
  	double x = cell.x(), y = cell.y();
    return std::sin(5 * x) * std::cos(M_PI * std::pow(y, 2) / 2);
}

int main() {
  	// Многопоточность
	threads::on();

    // Создание сетки
    Rectangle gen(0.0, 1.0, 0.0, std::sqrt(2));  // [x_min, x_max, y_min, y_max]
    gen.set_nx(200);
    gen.set_boundaries({.left=Boundary::WALL, .right=Boundary::WALL,
                        .bottom=Boundary::WALL, .top=Boundary::WALL});
    Mesh mesh(gen);

    // Переменные для хранения на сетке
    Storable<double> u_cur = mesh.add<double>("u_cur");
    Storable<double> u_orig = mesh.add<double>("u_orig");
	Storable<double> u_diff = mesh.add<double>("u_diff");

    // Файл для записи
    PvdFile pvd("poisson", "output");

	// Переменные для хранения на файле
	pvd.variables.add_cell_data("u_approx", u_cur);
	pvd.variables.add_cell_data("u_orig", u_orig);
	pvd.variables.add_cell_data("u_diff", u_diff);

	// Точное значение
	mesh.for_each(
		[&](Cell cell) {
			cell[u_orig] = exact_solution(cell);
			cell[u_diff] = std::abs(cell[u_orig] - cell[u_cur]);
		}
	);

	// Замер скорости
	Stopwatch elapsed;

	// Гиперпарметры
	options_t opts{
		.max_iters = 3000,
		.atol = 1.0e-16,
		.rtol = 1.0e-16,
		.use_initial = false
	};

    // Решатель
    elapsed.resume();
    bicgstab(mesh, u_cur, OpL, RHS, opts);
	mesh.for_each(
		[&](Cell cell) {
			cell[u_diff] = std::abs(cell[u_orig] - cell[u_cur]);
		}
	);
	elapsed.stop();

	double err = mesh.max([&](Cell cell) -> double { return cell[u_diff]; });
	std::cout << "Max error: " << err << std::endl;

    std::cout << "Elapsed time: " << elapsed.extended_time()
              << " ( " << elapsed.milliseconds() << " ms)" << std::endl;

    pvd.save(mesh, 1);
    return 0;
}