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

constexpr double sigma = 2.5;
constexpr bool axial = false;
constexpr bool criterion = false; // true - критерий по оператору, false - по температуре

double exact_solution(const Cell& cell, double t) {
	double q = 10.0;

	double u_deg, front_deg, u_const, front_const;
	if (axial) {
		front_deg = 1 / (3 * sigma + 2);
		front_const = std::pow(2 * (3 * sigma + 2) / sigma *
							  std::pow(q / 2 / M_PI / std::beta(3 / 2, 1 + 1 / sigma), sigma), 1 / (3 * sigma + 2));
		u_deg = -3 / (3 * sigma + 2);
		u_const = std::pow(sigma * front_const * front_const / (6 * sigma + 4), 1 / sigma);
	} else {
		u_deg = -1 / (sigma + 1);
		u_const = std::pow(q / 4 / M_PI, 1 / (sigma + 1));

		front_deg = 1 / (2 * sigma + 2);
		front_const = std::pow(q * (sigma + 1) / (M_PI * sigma * u_const), 0.5);
	}

	double x = cell.x(), y = cell.y();
	double r = sqrt(x * x + y * y);
	bool before_front = r < front_const * std::pow(t, front_deg);
	return before_front ? u_const * std::pow(t, u_deg) * std::pow(1 - std::pow(r / front_const / std::pow(t, front_deg), 2), 1 / sigma) : 0.0;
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

void set_flags(Mesh &mesh, Storable<double> u, operator_t OpL) {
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
    Rectangle gen(-L, L, 0.0, H);  // [x_min, x_max, y_min, y_max]
    gen.set_nx(100);
    gen.set_boundaries({.left=Boundary::WALL, .right=Boundary::WALL,
                        .bottom=Boundary::WALL, .top=Boundary::WALL});
	gen.set_axial(axial);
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
				double coef = face.area(axial) * get_lambda(cell, face, u_coef) / (neib_c - cell_c).norm();
				double proj = face_n.dot(neib_c - cell_c) / (neib_c - cell_c).norm();
				res += (cell[u] - face.neib(u)) * coef * proj;
			}
		}
		return res;
	};

	double t_curr = 0.02;
	double t_end  = 0.25;

	double tau = 0.001;
	double nu = 0.6;

	rhs_t RHS = [&](const Cell& cell) -> double {
		double V = cell.volume(axial);
		return V * cell[u_curr] - tau * (1 - nu) * OpL(cell, u_curr, u_curr) + tau * V * func(cell, t_curr);
	};

	operator_t OpA = [&](const Cell& cell, Storable<double> u) -> double {
		double V = cell.volume(axial);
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

	mesh.set_max_level(3);
	Distributor distr;
	distr.merge = [&](const Children &children, Cell &parent) {
  		double sum = 0.0;
  		for (auto child: children) {
    		sum += child[u_next] * child.volume(axial);
  		}
  		parent[u_next] = sum / parent.volume(axial);
  		parent[u_curr] = parent[u_next];
  		parent[u_temp] = parent[u_next];
  		parent[u_orig] = exact_solution(parent, t_curr);
  		parent[u_diff] = std::abs(parent[u_orig] - parent[u_next]);
	};
	distr.split = [&](const Cell &parent, Children &children) {
  		for (auto child: children) {
    		child[u_next] = parent[u_next];
    		child[u_curr] = parent[u_curr];
    		child[u_temp] = parent[u_temp];
    		child[u_orig] = exact_solution(child, t_curr);
    		child[u_diff] = std::abs(child[u_orig] - child[u_next]);
  		}
	};
	mesh.set_distributor(distr);

    // Гиперпарметры
    options_t opts {
		.max_iters = 200,
		.rtol = 1e-5,
		.use_initial = true
//		.callback_period = 999,
//		.callback = callback,
    };
	unsigned log_period = 10;

    // Решатель
	unsigned n_step = 0, max_iters_outer = 30;
    Stopwatch elapsed(true);
	while (t_curr < t_end) {
		if (n_step % log_period == 0) {
			double err = mesh.sum([&](Cell cell) -> double {
				cell[u_orig] = exact_solution(cell, t_curr);
				cell[u_diff] = std::abs(cell[u_orig] - cell[u_next]);
				return cell[u_diff] * cell[u_diff] * cell.volume(axial);
			}, 0.0);
			err = std::sqrt(err);

			std::cout << "\tStep: " << std::setw(6) << n_step << ";"
					  << "\tTime: " << std::setw(8) << std::fixed << std::setprecision(3) << t_curr << ";"
					  << "\t\tError (L2): " << std::setw(8) << std::scientific << std::setprecision(2) << err << ";\n";

			pvd.save(mesh, t_curr);
		}

		for (int k = 0; k < max_iters_outer; ++k) {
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
		set_flags(mesh, u_next, OpA);
		mesh.refine();
		mesh.for_each([&](Cell& cell) {
			cell[u_curr] = cell[u_next];
		});
		t_curr += tau;
		n_step += 1;
	}

	double energy = mesh.sum([&](Cell cell) {
		return axial ? cell[u_next] * cell.volume(true) * 2 * M_PI : cell[u_next] * cell.volume();
	}, 0.0);

	std::cout << "Energy: " << energy << std::endl;
    elapsed.stop();

    std::cout << "Elapsed time: " << elapsed.extended_time()
              << " ( " << elapsed.milliseconds() << " ms)" << std::endl;
    return 0;
}