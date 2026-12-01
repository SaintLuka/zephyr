#include <cmath>
#include <zephyr/geom/generator/rectangle.h>
#include <zephyr/mesh/euler/eu_mesh.h>
#include <zephyr/io/pvd_file.h>
#include <zephyr/utils/threads.h>
#include <zephyr/utils/stopwatch.h>

#include <zephyr/math/sle/iter_methods.h>
#include <zephyr/utils/pyplot.h>
#include <zephyr/utils/numpy.h>

using namespace zephyr;
using namespace zephyr::geom;
using namespace zephyr::mesh;
using namespace zephyr::io;
using namespace zephyr::math::iter_methods;
using generator::Rectangle;
using zephyr::utils::Stopwatch;
using zephyr::utils::threads;

double tau = 0.001, nu = 0.9;
double t_cur = tau, t_end = 1.0;
int mesh_size = 100000;
double L = 10.0, H = 10.0;
double sigma = 1.0;
double q = 10.0;
Storable<double> u_tmp, u_cur;
double front_const = std::pow(q / (2 * M_PI * std::beta(1.5, 1 + 1 / sigma))
							  * std::pow(2 + 4 / sigma, 1 / sigma), sigma / (3 * sigma + 2));
double u_const = std::pow(sigma * front_const * front_const / (2 * (sigma + 2)), 1 / sigma);
double eps = 1e-4, omega = 0.3, front_eps = 1e-3;

double axial_volume(const EuCell& cell) {
	return cell.volume() * 2 * M_PI * cell.y();
}

double axial_area(const EuFace& face) {
	return face.area() * 2 * M_PI * face.y();
}

double get_lambda(const EuCell& cell, const EuFace& face, Storable<double> u) {
	double coef = (face.center() - cell.center()).norm() / (face.neib_center() - cell.center()).norm();
	double lam_i = std::pow(cell[u] + 1e-6, sigma);
	double lam_j = std::pow(face.neib(u) + 1e-6, sigma);
	return (1 - coef) * lam_i + coef * lam_j;
}

double init_cond(const EuCell& cell) {
	double radial = std::hypot(cell.x(), cell.y());
	double cur_front = front_const * std::pow(t_cur, 1 / (2 + 3 * sigma));
	bool before_front = radial < cur_front;
	return before_front ? u_const * std::pow(t_cur, -3 / (2 + 3 * sigma))
						  * std::pow(1 - std::pow(radial / cur_front, 2), 1 / sigma) : 0.0;
}

double func(const EuCell& cell) {
	return 0.0;
}

operator_t OpP = [](const EuCell& cell, Storable<double> u) {
	double res = cell[u];
	return res;
};

operator_t OpL1 = [](const EuCell& cell, Storable<double> u) {
	double res = 0.0;
    for (auto face: cell.faces()) {
    	if (!face.is_boundary())  {
          	double coef = face.area(true) /
                        (face.neib_center() - cell.center()).norm() /
                        cell.volume(true) * get_lambda(cell, face, u_tmp);
    		double proj = face.normal().dot(face.neib_center() - cell.center()) / face.normal().norm() / (face.neib_center() - cell.center()).norm();
    		res += (cell[u] - face.neib(u)) * coef * proj;
    	}
    }
    return res;
};

operator_t OpL2 = [](const EuCell& cell, Storable<double> u) {
	double res = 0.0;
	for (auto face: cell.faces()) {
		if (!face.is_boundary())  {
			double coef = face.area(true) /
					  (face.neib_center() - cell.center()).norm() /
					  cell.volume(true) * get_lambda(cell, face, u);
			double proj = face.normal().dot(face.neib_center() - cell.center()) / face.normal().norm() / (face.neib_center() - cell.center()).norm();
			res += (cell[u] - face.neib(u)) * coef * proj;
		}
	}
	return res;
};

operator_t OpA = [](const EuCell& cell, Storable<double> u) {
	return OpP(cell, u) + tau * nu * OpL1(cell, u);
};

rhs_t RHS = [](const EuCell& cell) {
    double res = func(cell);
	res *= tau;
	res += OpP(cell, u_cur) - tau * (1 - nu) * OpL2(cell, u_cur);
    return res;
};

double aim_func(const EuCell& cell) {
	double radial = std::hypot(cell.x(), cell.y());
	double cur_front = front_const * std::pow(t_cur, 1 / (2 + 3 * sigma));
	bool before_front = radial < cur_front;
	return before_front ? u_const * std::pow(t_cur, -3 / (2 + 3 * sigma))
						  * std::pow(1 - std::pow(radial / cur_front, 2), 1 / sigma) : 0.0;
}

void callback(EuMesh& mesh, Storable<double> u, int iter_num, double r_err) {
	// static std::ofstream log("iterations.log");
	// double norm_r = mesh.sum([&](EuCell cell) {
	// 	double tmp = RHS(cell, u) - OpL(cell, u);
	// 	return tmp * tmp;
	// }, 0.0);
	// log << "Iteration: " << iter_num << "; Error: " << std::sqrt(norm_r) << std::endl;
}

int main() {
  	//Многопоточность
	threads::on();

    //Создание сетки
    Rectangle gen(-H, H, 0.0, L, false);  // [x_min, x_max, y_min, y_max]
    gen.set_size(mesh_size);
    gen.set_boundaries({.left=Boundary::WALL, .right=Boundary::WALL,
                        .bottom=Boundary::WALL, .top=Boundary::WALL});
	gen.set_axial(true);
    EuMesh mesh(gen);

    //Переменные для хранения на сетке
    Storable<double> u_next = mesh.add<double>("u_next");
	u_tmp = mesh.add<double>("u_tmp");
	u_cur = mesh.add<double>("u_cur");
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
        	cell[u_next] = init_cond(cell);
        	cell[u_diff] = std::abs(cell[u_orig] - cell[u_next]);
        	cell[u_cur] = cell[u_next];
			cell[u_tmp] = cell[u_cur];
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

	double num = 1.0, denom = 1.0;
    //Решатель
    elapsed.resume();
	for (int i = 1; i <= int(t_end / tau); i++) {
		num = 1.0; denom = 1.0;

		if (i % 1 == 0) {
			double err = mesh.sum([&](EuCell cell) {
				return std::pow(cell[u_orig] - cell[u_cur], 2);
			}, 0.0);
			std::cout << "Current time: \t" << t_cur << "\tError: \t" << std::sqrt(err) / mesh_size << std::endl;
		}
		pvd.save(mesh, t_cur);
		t_cur += tau;

		while (num / denom > eps) {
			bicgstab(mesh, u_next, OpA, RHS, opts);
			Eigen::Vector2d tmp = mesh.sum([&](EuCell cell) {
				cell[u_orig] = aim_func(cell);
				cell[u_next] = omega * cell[u_next] + (1 - omega) * cell[u_tmp];
				double res_diff = std::pow(cell[u_next] - cell[u_tmp], 2);
				cell[u_tmp] = cell[u_next];
				cell[u_diff] = std::abs(cell[u_orig] - cell[u_next]);
				return Eigen::Vector2d({res_diff, std::pow(cell[u_next], 2)});
			}, Eigen::Vector2d({0.0, 0.0}));
			num = std::sqrt(tmp[0]);
			denom = std::sqrt(tmp[1]);
		}
		mesh.for_each([&](EuCell& cell) {
			cell[u_cur] = cell[u_next];
		});
	}

	double energy = mesh.sum([&](EuCell cell) {
		return cell[u_cur] * cell.volume(true) * 2 * M_PI;
	}, 0.0);
	std::cout << "Energy: " << energy << std::endl;
    elapsed.stop();

    std::cout << "Elapsed time: " << elapsed.extended_time()
              << " ( " << elapsed.milliseconds() << " ms)" << std::endl;
    return 0;
}