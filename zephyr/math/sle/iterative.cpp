#include <iostream>
#include <zephyr/utils/threads.h>
#include <zephyr/math/sle/iterative.h>

namespace zephyr::math::iterative {

using zephyr::utils::threads;

void sd(Mesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts) {
	//Использовать начальное приближение?
	if (!opts.use_initial) {
    	mesh.for_each([u](Cell cell) {
            cell[u] = 0.0;
    	});
	}

    //Переменные для хранения на сетке
	Storable<double> r_cur, lr_cur, lr_prev;
	r_cur = !mesh.contain_field<double>("r_cur") ? mesh.add<double>("r_cur") : mesh.find_field<double>("r_cur");
	lr_cur = !mesh.contain_field<double>("lr_cur") ? mesh.add<double>("lr_cur") : mesh.find_field<double>("lr_cur");
	lr_prev = !mesh.contain_field<double>("lr_prev") ? mesh.add<double>("lr_prev") : mesh.find_field<double>("lr_prev");

    //Инициализация правой части
    double norm_rhs = std::sqrt(mesh.sum([&](Cell cell) {
    	double tmp = RHS(cell);
        cell[r_cur] = OpL(cell, u) - tmp;
        return tmp * tmp;
    }, 0.0));

    norm_rhs = std::sqrt(norm_rhs);

    // Если правая часть равна 0, то завершаем функцию
    if (norm_rhs == 0) {
    	mesh.for_each([u](Cell cell) {
			cell[u] = 0.0;
		});
        if (opts.callback) {
          	opts.callback(mesh, u, 1, 0.0);
        }
        return;
    }

    mesh.for_each([&](Cell cell) {
      	cell[lr_cur] = OpL(cell, r_cur);
    });

    int counter = 1;
    double tau, norm_r;
    double tau_num = 0, tau_denom = 0;

	Eigen::Vector3d tmp = mesh.sum([&](Cell cell) {
		return Eigen::Vector3d({cell[r_cur] * cell[r_cur], cell[r_cur] * cell[lr_cur], cell[r_cur] * cell[r_cur]});
    }, Eigen::Vector3d({0.0, 0.0, 0.0}));
	tau_num = tmp[0];
	tau_denom = tmp[1];
	norm_r = std::sqrt(tmp[2]);

    //Начало цикла
	while (counter <= opts.max_iters) {
		if (norm_r <= std::max(opts.rtol * norm_rhs, opts.atol)) {
			if (opts.callback) {
				opts.callback(mesh, u, counter, norm_r / norm_rhs);
			}
			break;
		}
    	mesh.swap(lr_cur, lr_prev);

        //Обновление значения тау
    	tau = tau_num / tau_denom;

        //Подсчет ошибки, обновление невязки и обновление приближения
    	Eigen::Vector3d tmp = mesh.sum([&](Cell cell) {
			cell[u] -= tau * cell[r_cur];
			cell[r_cur] -= tau * cell[lr_prev];
			cell[lr_cur] = cell[lr_prev] - tau * OpL(cell, lr_prev);
			return Eigen::Vector3d({cell[r_cur] * cell[r_cur], cell[lr_cur] * cell[r_cur], cell[r_cur] * cell[r_cur]});
		}, Eigen::Vector3d({0.0, 0.0, 0.0}));

		tau_num = tmp[0];
		tau_denom = tmp[1];
    	norm_r = std::sqrt(tmp[2]);

		if ((counter % opts.callback_period == 0) && (opts.callback)) {
			opts.callback(mesh, u, counter, norm_r / norm_rhs);
		}
		counter++;
    }

	// Удаление переменных на сетке, если нужно
	if (!opts.keep_cache) {
		mesh.pop(lr_prev);
		mesh.pop(lr_cur);
		mesh.pop(r_cur);
	}
}

void cg(Mesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts) {
	//Использовать начальное приближение?
	if (!opts.use_initial) {
    	mesh.for_each([&](Cell cell) {
            cell[u] = 0.0;
    	});
	}

    //Переменные для хранения на сетке
	Storable<double> r_cur, p_cur, lp_cur;
	r_cur = !mesh.contain_field<double>("r_cur") ? mesh.add<double>("r_cur") : mesh.find_field<double>("r_cur");
	p_cur = !mesh.contain_field<double>("p_cur") ? mesh.add<double>("p_cur") : mesh.find_field<double>("p_cur");
	lp_cur = !mesh.contain_field<double>("lp_cur") ? mesh.add<double>("lp_cur") : mesh.find_field<double>("lp_cur");

    // Инициализация начальных значений для r_cur и p_cur
    double norm_rhs = std::sqrt(mesh.sum([&](Cell cell) {
    	double tmp = RHS(cell);
      	cell[r_cur] = OpL(cell, u) - tmp;
        cell[p_cur] = -cell[r_cur];
        return tmp * tmp;
    }, 0.0));

	norm_rhs = std::sqrt(norm_rhs);

	// Если правая часть равна 0, то завершаем функцию
	if (norm_rhs == 0) {
		mesh.for_each([&](Cell cell) {
			cell[u] = 0.0;
		});
		if (opts.callback) {
			opts.callback(mesh, u, 1, 0.0);
		}
		return;
	}

    int counter = 1;
    double tau, norm_r;
    double tau_num_prev;
    double beta;

	double tau_num_cur = mesh.sum([&](Cell cell) {
		return cell[r_cur] * cell[r_cur];
	}, 0.0);

    double tau_denom = mesh.sum([&](Cell cell) {
	    cell[lp_cur] = OpL(cell, p_cur);
	    return cell[lp_cur] * cell[p_cur];
    }, 0.0);

	norm_r = std::sqrt(tau_num_cur);

    while (counter <= opts.max_iters) {
    	if (norm_r <= std::max(opts.rtol * norm_rhs, opts.atol)) {
    		if (opts.callback) {
    			opts.callback(mesh, u, counter, norm_r / norm_rhs);
    		}
    		break;
    	}
        tau = tau_num_cur / tau_denom;
        Eigen::Vector2d tmp = mesh.sum([&](Cell cell) {
          	cell[u] += tau * cell[p_cur];
          	cell[r_cur] += tau * cell[lp_cur];
            return Eigen::Vector2d({cell[r_cur] * cell[r_cur], std::abs(cell[r_cur])});
        }, Eigen::Vector2d({0.0, 0.0}));
    	tau_num_prev = tau_num_cur;
    	tau_num_cur = tmp[0];

    	norm_r = std::sqrt(tmp[1]);

        beta = tau_num_cur / tau_num_prev;

        tau_denom = mesh.sum([&](Cell cell) {
          	cell[p_cur] = -cell[r_cur] + beta * cell[p_cur];
            cell[lp_cur] = beta * cell[lp_cur] - OpL(cell, r_cur);
            return cell[lp_cur] * cell[p_cur];
        }, 0.0);

    	if ((counter % opts.callback_period == 0) && (opts.callback)) {
    		opts.callback(mesh, u, counter, norm_r / norm_rhs);
    	}
    	counter++;
    }

	// Удаление переменных на сетке, если нужно
	if (!opts.keep_cache) {
		mesh.pop(lp_cur);
		mesh.pop(p_cur);
		mesh.pop(r_cur);
	}
}

void bicgstab(Mesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts) {
  	//Использовать начальное приближение?
	if (!opts.use_initial) {
		mesh.for_each([&](Cell cell) {
			cell[u] = 0.0;
		});
	}

	//Переменные для хранения на сетке
	Storable<double> r_cur, p_cur, lp_cur, lp_prev, llp_prev, s_cur, ls_cur, r0;
	r_cur = !mesh.contain_field<double>("r_cur") ? mesh.add<double>("r_cur") : mesh.find_field<double>("r_cur");
	p_cur = !mesh.contain_field<double>("p_cur") ? mesh.add<double>("p_cur") : mesh.find_field<double>("p_cur");
	lp_cur = !mesh.contain_field<double>("lp_cur") ? mesh.add<double>("lp_cur") : mesh.find_field<double>("lp_cur");
	lp_prev = !mesh.contain_field<double>("lp_prev") ? mesh.add<double>("lp_prev") : mesh.find_field<double>("lp_prev");
	llp_prev = !mesh.contain_field<double>("llp_prev") ? mesh.add<double>("llp_prev") : mesh.find_field<double>("llp_prev");
	s_cur = !mesh.contain_field<double>("s_cur") ? mesh.add<double>("s_cur") : mesh.find_field<double>("s_cur");
	ls_cur = !mesh.contain_field<double>("ls_cur") ? mesh.add<double>("ls_cur") : mesh.find_field<double>("ls_cur");
	r0 = !mesh.contain_field<double>("r0") ? mesh.add<double>("r0") : mesh.find_field<double>("r0");


	// Инициализация начальных значений для r_cur и p_cur
	double norm_rhs = mesh.sum([&](Cell cell) {
		double tmp = RHS(cell);
		cell[r_cur] = tmp - OpL(cell, u);
		cell[r0] = cell[r_cur];
		cell[p_cur] = cell[r_cur];
		return tmp * tmp;
	}, 0.0);

	norm_rhs = std::sqrt(norm_rhs);

	// Если правая часть равна 0, то завершаем функцию
	if (norm_rhs == 0) {
		mesh.for_each([&](Cell cell) {
			cell[u] = 0.0;
		});
		if (opts.callback) {
			opts.callback(mesh, u, 1, 0.0);
		}
		return;
	}

	int counter = 1;
	double alpha, norm_r = 0.0;
	double w, w_num, w_denom;
	double beta, beta_num1, beta_num2;

	Eigen::Vector3d tmp = mesh.sum([&](Cell cell) {
		cell[lp_cur] = OpL(cell, p_cur);
		return Eigen::Vector3d({cell[r0] * cell[r_cur], cell[lp_cur] * cell[r0], cell[r_cur] * cell[r_cur]});
	}, Eigen::Vector3d({0.0, 0.0, 0.0}));

	double alpha_num = tmp[0];
	double alpha_denom = tmp[1];

	norm_r = std::sqrt(tmp[2]);

	while (counter <= opts.max_iters) {
		if (norm_r <= std::max(opts.rtol * norm_rhs, opts.atol)) {
			if (opts.callback) {
				opts.callback(mesh, u, counter, norm_r / norm_rhs);
			}
			break;
		}
		mesh.swap(lp_prev, lp_cur);
		alpha = alpha_num / alpha_denom;

		Eigen::Vector4d tmp = mesh.sum([&](Cell cell) {
			cell[s_cur] = cell[r_cur] - alpha * cell[lp_prev];
			cell[llp_prev] = OpL(cell, lp_prev);
			cell[ls_cur] = OpL(cell, r_cur) - alpha * cell[llp_prev];
			return Eigen::Vector4d({cell[s_cur] * cell[ls_cur], cell[ls_cur] * cell[ls_cur],
					cell[r0] * cell[s_cur], cell[r0] * cell[ls_cur]});
		}, Eigen::Vector4d({0.0, 0.0, 0.0, 0.0}));
		w_num = tmp[0];
		w_denom = tmp[1];
		beta_num1 = tmp[2];
		beta_num2 = tmp[3];

		w = w_num / w_denom;
		beta = (beta_num1 / w - beta_num2) / alpha_denom;


		Eigen::Vector3d tmp1 = mesh.sum([&](Cell cell) {
			cell[u] += alpha * cell[p_cur] + w * cell[s_cur];
			cell[r_cur] = cell[s_cur] - w * cell[ls_cur];
			cell[p_cur] = cell[r_cur] + beta * (cell[p_cur] - w * cell[lp_prev]);
			cell[lp_cur] = cell[ls_cur] + beta * cell[lp_prev] - w * (OpL(cell, ls_cur) + beta * cell[llp_prev]);
			return Eigen::Vector3d({cell[r0] * cell[r_cur], cell[r0] * cell[lp_cur], cell[r_cur] * cell[r_cur]});
		}, Eigen::Vector3d({0.0, 0.0, 0.0}));
		alpha_num = tmp1[0];
		alpha_denom = tmp1[1];
		norm_r = std::sqrt(tmp1[2]);

		if ((counter % opts.callback_period == 0) && (opts.callback)) {
			opts.callback(mesh, u, counter, norm_r / norm_rhs);
		}
		counter++;
	}

	// Удаление переменных на сетке, если нужно
	if (!opts.keep_cache) {
		mesh.pop(r0);
		mesh.pop(ls_cur);
		mesh.pop(s_cur);
		mesh.pop(llp_prev);
		mesh.pop(lp_prev);
		mesh.pop(lp_cur);
		mesh.pop(p_cur);
		mesh.pop(r_cur);
	}
}

} // namespace zephyr::math::iterative