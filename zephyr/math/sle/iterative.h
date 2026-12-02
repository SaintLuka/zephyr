/// @file iterative.h
/// Решение систем линейных уравнений (Ax = F) при помощи итерационных методов
/// Во всех функциях решение записывается на сетку (mesh) по переменной "u"

#pragma once

#include <zephyr/mesh/euler/eu_mesh.h>

namespace zephyr::math::iterative {

using namespace zephyr::mesh;

/// Оператор, действующий на сетку (Ax)
using operator_t = std::function<double(const EuCell&, Storable<double>)>;

/// Правая часть уравнения (F)
using rhs_t = std::function<double(const EuCell&)>;

/// Гиперпараметры методов
struct options_t {
    int max_iters = 10000;                                             // Максимальное количество итераций
    double atol = 0.0;                                                 // Абсолютная точность
    double rtol = 0.0;                                                 // Относительная точность, при которой завершается работа алгоритма
    unsigned callback_period = 1000;                                   // Частота вызова функции логирования
    bool use_initial = false;                                          // Использовать начальное приближение?
    std::function<void(EuMesh&, Storable<double>, int, double)> callback = nullptr; // Фунция для логирования (int - к-во итераций, double - ошибка)
    Storable<double> r_cur, p_cur, lp_cur, lr_cur, lr_prev, lp_prev, llp_prev, s_cur, ls_cur, r0;
};

/// Метод скорейшего спуска (Steepest Descent)
void sd(EuMesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts);

/// Метод сопряженных градиентов (Conjugate Gradient)
void cg(EuMesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts);

/// Стабилизированный метод бисопряженных градиентов (Biconjugate Gradient Stablized)
void bicgstab(EuMesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts);

} // namespace zephyr::math::iterative