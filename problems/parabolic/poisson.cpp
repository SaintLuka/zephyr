#include <cmath>
#include <zephyr/geom/generator/rectangle.h>
#include <zephyr/mesh/euler/eu_mesh.h>
#include <zephyr/io/pvd_file.h>
#include <zephyr/utils/threads.h>
#include <zephyr/utils/stopwatch.h>
#include <zephyr/math/sle/iter_methods.h>

using namespace zephyr::geom;
using namespace zephyr::mesh;
using namespace zephyr::math::iter_methods;
using namespace zephyr::io;
using generator::Rectangle;
using zephyr::utils::Stopwatch;
using zephyr::utils::threads;

double left_x(const EuCell& cell) {
    return 0.0;
}

double right_x(const EuCell& cell) {
  	double y = cell.y();
    return std::sin(5) * std::cos(M_PI * std::pow(y, 2) / 2);
}

double left_y(const EuCell& cell) {
  	double x = cell.x();
    return std::sin(5 * x);
}

double right_y(const EuCell& cell) {
    double x = cell.x();
  	return -std::sin(5 * x);
}

double func(const EuCell& cell) {
  	double x = cell.x();
    double y = cell.y();
    return std::sin(5 * x) * (
        (25 + std::pow(M_PI * y, 2)) * std::cos(M_PI * std::pow(y, 2) / 2) +
        M_PI * std::sin(M_PI * std::pow(y, 2) / 2)
    );
}

operator_t OpL = [](const EuCell& cell, Storable<double> u) {
	double res = 0.0;
    for (auto face: cell.faces()) {
    	if (face.is_boundary()) {
          	double coef = face.area() /
                        (face.center() - cell.center()).norm() /
                        cell.volume();
    		res += cell[u] * coef;
    	} else {
          	double coef = face.area() /
                        (face.neib_center() - cell.center()).norm() /
                        cell.volume();
    		res += (cell[u] - face.neib(u)) * coef;
    	}
    }
    return res;
};

rhs_t RHS = [](const EuCell& cell) {
    double res = func(cell);
    for (auto face: cell.faces()) {
    	if (face.is_boundary()) {
          	double coef = face.area() /
                        (face.center() - cell.center()).norm() /
                        cell.volume();
    		if (face.normal().x() < 0) {
               	res += left_x(cell) * coef;
            } else if (face.normal().x() > 0) {
              	res += right_x(cell) * coef;
            } else if (face.normal().y() < 0) {
              	res += left_y(cell) * coef;
            } else if (face.normal().y() > 0) {
            	res += right_y(cell) * coef;
            }
    	}
	}
    return res;
};

double aim_func(const EuCell& cell) {
  	double x = cell.x(), y = cell.y();
    return std::sin(5 * x) * std::cos(M_PI * std::pow(y, 2) / 2);
}

int main() {
  	//Многопоточность
	threads::on();

    //Создание сетки
    Rectangle gen(0.0, 1.0, 0.0, sqrt(2), true);  // [x_min, x_max, y_min, y_max]
    gen.set_nx(200);
    gen.set_boundaries({.left=Boundary::WALL, .right=Boundary::WALL,
                        .bottom=Boundary::WALL, .top=Boundary::WALL});
    EuMesh mesh(gen);

    //Переменные для хранения на сетке
    Storable<double> u_cur = mesh.add<double>("u_cur");
    Storable<double> u_orig = mesh.add<double>("u_orig");
	Storable<double> u_diff = mesh.add<double>("u_diff");

    //Файл для записи
    PvdFile pvd("poisson", "output");

	//Переменные для хранения на файле
	pvd.variables.append("u_approx", u_cur);
	pvd.variables.append("u_orig", u_orig);
	pvd.variables.append("u_diff", u_diff);

	//Точное значение
	mesh.for_each(
		[&](EuCell cell) {
			cell[u_orig] = aim_func(cell);
			cell[u_cur] = 0.0;
			cell[u_diff] = std::abs(cell[u_orig] - cell[u_cur]);
		}
	);

	//Замер скорости
	Stopwatch elapsed;

	//Гиперпарметры
	options_t opts;
	opts.max_iters = 3000;
	opts.atol = 1e-16;
	opts.rtol = 1e-16;
	// opts.callback = callback;
	// opts.callback_period = 10;
	opts.use_initial = true;
	opts.r_cur = mesh.add<double>("r_cur");
	opts.p_cur = mesh.add<double>("p_cur");
	opts.lp_cur = mesh.add<double>("lp_cur");
	opts.lp_prev = mesh.add<double>("lp_prev");
	opts.llp_prev = mesh.add<double>("llp_prev");
	opts.s_cur = mesh.add<double>("s_cur");
	opts.ls_cur = mesh.add<double>("ls_cur");
	opts.r0 = mesh.add<double>("r0");

    //Решатель
    elapsed.resume();
    bicgstab(mesh, u_cur, OpL, RHS, opts);
	mesh.for_each(
		[&](EuCell cell) {
			cell[u_diff] = std::abs(cell[u_orig] - cell[u_cur]);
		}
	);
    elapsed.stop();

    std::cout << "Elapsed time: " << elapsed.extended_time()
              << " ( " << elapsed.milliseconds() << " ms)" << std::endl;

    pvd.save(mesh, 1);
    return 0;
}