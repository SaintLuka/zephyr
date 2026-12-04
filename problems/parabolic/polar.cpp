#include <cmath>
#include <zephyr/geom/generator/rectangle.h>
#include <zephyr/mesh/mesh.h>
#include <zephyr/io/pvd_file.h>
#include <zephyr/utils/threads.h>
#include <zephyr/utils/stopwatch.h>

#include <zephyr/math/sle/iterative.h>
#include <zephyr/utils/numpy.h>

using namespace zephyr;
using namespace zephyr::geom;
using namespace zephyr::mesh;
using namespace zephyr::io;
using namespace zephyr::math::iterative;
using generator::Rectangle;
using zephyr::utils::Stopwatch;
using zephyr::utils::threads;

constexpr double sigma = 1.0;

double exact_solution(const Cell& cell, double t) {
	double q = 10.0;

	double x = cell.x(), y = cell.y();
	double r = sqrt(x * x + y * y);
	bool before_front = r < 2 / std::sqrt(sigma / (sigma + 1)) * std::pow(t, 0.5 / sigma);
	return before_front ? (q / (4 * M_PI)) * std::pow(t, -1 / sigma) * std::pow(1 - sigma / (4 * (sigma + 1)) * r * r / std::pow(t, 1 / sigma), 1 / sigma) : 0.0;
}

double get_lambda(const Cell& cell, const Face& face, Storable<double> u) {
	Vector3d face_c = face.center();
	Vector3d cell_c = cell.center();
	Vector3d neib_c = face.neib_center();

	double coef = (face_c - cell_c).norm() / ((neib_c - face_c).norm() + (cell_c - face_c).norm());
	double lam_i = std::pow(cell[u] + 1e-6, sigma);
	double lam_j = std::pow(face.neib(u) + 1e-6, sigma);
	return (1 - coef) * lam_i + coef * lam_j;
}

double func(const Cell& cell, double t) {
	return 0.0;
}

void callback(Mesh& mesh, Storable<double> u, int iter_num, double r_err) {
	// static std::ofstream log("iterations.log");
	// double norm_r = mesh.sum([&](Cell cell) {
	// 	double tmp = RHS(cell, u) - OpL(cell, u);
	// 	return tmp * tmp;
	// }, 0.0);
	// log << "Iteration: " << iter_num << "; Error: " << std::sqrt(norm_r) << std::endl;
}

int main() {
  	//Многопоточность
	threads::on();

    //Создание сетки
	double L = 2.0, H = 2.0;
    Rectangle gen(-L, L, -H, H);  // [x_min, x_max, y_min, y_max]
    gen.set_nx(100);
    gen.set_boundaries({.left=Boundary::WALL, .right=Boundary::WALL,
                        .bottom=Boundary::WALL, .top=Boundary::WALL});
    Mesh mesh(gen);

    //Переменные для хранения на сетке
    Storable<double> u_next = mesh.add<double>("u_next");
	Storable<double> u_temp = mesh.add<double>("u_temp");
	Storable<double> u_curr = mesh.add<double>("u_curr");
    Storable<double> u_orig = mesh.add<double>("u_orig");
	Storable<double> u_diff = mesh.add<double>("u_diff");

    //Файл для записи
    PvdFile pvd("poisson", "output");

    //Переменные для хранения на файле
    pvd.variables.add_cell_data("u_approx", u_next);
    pvd.variables.add_cell_data("u_orig", u_orig);
	pvd.variables.add_cell_data("u_diff", u_diff);

	// Действие оператора L(u_coef) @ u.
	auto OpL = [](const Cell& cell, Storable<double> u_coef, Storable<double> u) -> double {
		Vector3d cell_c = cell.center();
		double res = 0.0;
		for (auto face: cell.faces()) {
			if (!face.is_boundary())  {
				Vector3d face_n = face.normal();
				Vector3d neib_c = face.neib_center();
				double coef = face.area() * get_lambda(cell, face, u_coef) / (neib_c - cell_c).norm();
				double proj = face_n.dot(neib_c - cell_c) / (neib_c - cell_c).norm();
				res += (cell[u] - face.neib(u)) * coef * proj;
			}
		}
		return res;
	};

	double t_curr = 0.05;
	double t_end  = 0.20;

	double tau = 0.001;
	double nu = 0.6;

	rhs_t RHS = [&](const Cell& cell) -> double {
		double V = cell.volume();
		return V * cell[u_curr] - tau * (1 - nu) * OpL(cell, u_curr, u_curr) + tau * V * func(cell, t_curr);
	};

	operator_t OpA = [&](const Cell& cell, Storable<double> u) -> double {
		double V = cell.volume();
		return V * cell[u] + tau * nu * OpL(cell, u_temp, u);
	};

	// Точное значение
	mesh.for_each(
		[&](Cell cell) {
			cell[u_orig] = exact_solution(cell, t_curr);
			cell[u_next] = exact_solution(cell, t_curr);
			cell[u_diff] = std::abs(cell[u_orig] - cell[u_next]);
			cell[u_curr] = cell[u_next];
			cell[u_temp] = cell[u_next];
		}
	);

    // Гиперпарметры
    options_t opts {
		.max_iters = 3000,
		.atol = 1e-9,
		.rtol = 1e-9,
		// .callback = callback,
		// .callback_period = 10,
		.use_initial = true
    };

    // Решатель
	int n_step = 0;
    Stopwatch elapsed(true);
	while (t_curr < t_end) {
		if (n_step % 1 == 0) {
			double err = mesh.sum([&](Cell cell) -> double {
				cell[u_orig] = exact_solution(cell, t_curr);
				cell[u_diff] = std::abs(cell[u_orig] - cell[u_next]);
				return cell[u_diff] * cell[u_diff] * cell.volume();
			}, 0.0);
			err = std::sqrt(err);

			std::cout << "\tStep: " << std::setw(6) << n_step << ";"
					  << "\tTime: " << std::setw(8) << std::fixed << std::setprecision(3) << t_curr << ";"
					  << "\t\tError (L2): " << std::setw(8) << std::scientific << std::setprecision(2) << err << ";\n";

			pvd.save(mesh, t_curr);
		}

		for (int k = 0; k < 30; ++k) {
			bicgstab(mesh, u_next, OpA, RHS, opts);
			Eigen::Vector2d tmp = mesh.sum([&](Cell cell) {
				double res_diff = std::pow(cell[u_next] - cell[u_temp], 2);
				cell[u_temp] = cell[u_next];
				return Eigen::Vector2d({res_diff, std::pow(cell[u_next], 2)});
			}, Eigen::Vector2d({0.0, 0.0}));
			double err = std::sqrt(tmp[0] / tmp[1]);
			if (err < 1.0e-4) {
				break;
			}
		}
		mesh.for_each([&](Cell& cell) {
			cell[u_curr] = cell[u_next];
		});
		t_curr += tau;
		n_step += 1;
	}

	double energy = mesh.sum([&](Cell cell) {
		return cell[u_next] * cell.volume();
	}, 0.0);

	std::cout << "Energy: " << energy << std::endl;
    elapsed.stop();

    std::cout << "Elapsed time: " << elapsed.extended_time()
              << " ( " << elapsed.milliseconds() << " ms)" << std::endl;
    return 0;
}