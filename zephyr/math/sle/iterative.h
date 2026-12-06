/// @file iterative.h
/// Решение систем линейных уравнений (Ax = F) при помощи итерационных методов
/// Во всех функциях решение записывается на сетку (mesh) по переменной "u"

#pragma once

#include <zephyr/mesh/mesh.h>

namespace zephyr::math::iterative {

using namespace zephyr::mesh;

/// Оператор, действующий на сетку (Ax)
using operator_t = std::function<double(const Cell&, Storable<double>)>;

/// Правая часть уравнения (F)
using rhs_t = std::function<double(const Cell&)>;

/// Гиперпараметры методов
struct options_t {
    std::optional<int> max_iters{}; ///< Максимальное количество итераций
    double atol = 0.0;              ///< Абсолютная точность
    double rtol = 1.0e-5;           ///< Относительная точность, при которой завершается работа алгоритма
    bool use_initial = false;       ///< Использовать начальное приближение?
    bool keep_cache = false;        ///< Хранить временные переменные на сетке?
    int callback_period = 1000;     ///< Частота вызова функции логирования

    /// Функция для логирования (int - к-во итераций, double - ошибка)
    std::function<void(Mesh&, Storable<double>, int, double)> callback = nullptr;
};

/// Метод скорейшего спуска (Steepest Descent)
void sd(Mesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts);

/// Метод сопряженных градиентов (Conjugate Gradient)
void cg(Mesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts);

/// Стабилизированный метод бисопряженных градиентов (Biconjugate Gradient Stablized)
void bicgstab(Mesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts);

} // namespace zephyr::math::iterative