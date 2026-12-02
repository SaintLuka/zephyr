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
    int max_iters = 10000;                                             // Максимальное количество итераций
    double atol = 0.0;                                                 // Абсолютная точность
    double rtol = 0.0;                                                 // Относительная точность, при которой завершается работа алгоритма
    unsigned callback_period = 1000;                                   // Частота вызова функции логирования
    bool use_initial = false;                                          // Использовать начальное приближение?
    std::function<void(Mesh&, Storable<double>, int, double)> callback = nullptr; // Функция для логирования (int - к-во итераций, double - ошибка)
    bool keep_cache = false;                                           // Удалять временные переменные на сетке?
};

/// Метод скорейшего спуска (Steepest Descent)
void sd(Mesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts);

/// Метод сопряженных градиентов (Conjugate Gradient)
void cg(Mesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts);

/// Стабилизированный метод бисопряженных градиентов (Biconjugate Gradient Stablized)
void bicgstab(Mesh& mesh, Storable<double> u, const operator_t& OpL, const rhs_t& RHS, const options_t& opts);

} // namespace zephyr::math::iterative