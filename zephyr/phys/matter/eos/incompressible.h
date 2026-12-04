#pragma once

#include <zephyr/phys/matter/eos/eos.h>

namespace zephyr::phys {

/// @brief Формальное уравнение состояния для несжимаемого твердого тела
class Incompressible : public Eos {
public:
    double P0;
    double Cv;
    double T0;

    /// @brief Умный указатель на класс
    using Ptr = std::shared_ptr<Incompressible>;
    using Ref = const std::shared_ptr<Incompressible>&;

    /// @brief Конструктор с заданием параметров
    explicit Incompressible(double rho0, double P0 = 0.0,
                            double Cv = 1.0, double T0 = 0.0);

    /// @brief Конструктор для известных материалов
    explicit Incompressible(const std::string &name);

    /// @brief Создание указателя на базовый класс Eos
    template<typename... Args>
    static Incompressible::Ptr create(Args &&... args) {
        return std::make_shared<Incompressible>(std::forward<Args>(args)...);
    };

    /// @brief Основная формула. Давление от плотности и энергии
    /// @param options Передать {.deriv = true}, если необходимы производные
    dRdE pressure_re(double density, double energy,
                     const EosOptions& options = {}) const final;

    /// @brief Вспомогательная функция, удобна для задания начальных условий.
    dRdT pressure_rT(double density, double temperature,
                     const EosOptions& options = {}) const final;

    /// @brief Основная формула. Энергия от плотности и давления
    dRdP energy_rP(double density, double pressure,
                   const EosOptions& options = {}) const final;

    /// @brief Вспомогательная функция, удобна для задания начальных условий.
    dRdT energy_rT(double density, double temperature,
                   const EosOptions& options = {}) const final;

    /// @brief Вспомогательная функция, удобна для задания начальных условий
    double temperature_rP(double density, double pressure,
                          const EosOptions& options = {}) const final;

    /// @brief Скорость звука от плотности и энергии
    double sound_speed_re(double density, double energy,
                          const EosOptions& options = {}) const final;

    /// @details Скорость звука от плотности и давления
    double sound_speed_rP(double density, double pressure,
                          const EosOptions& options = {}) const final;

    /// @brief Удельный объем по давлению и температуре. Функция используется
    /// в формулах для PT-замыкания.
    /// @param options Передать {.deriv = true}, если необходимы производные
    dPdT volume_PT(double pressure, double temperature,
                   const EosOptions& options = {}) const final;

    /// @brief Внутренняя энергия по давлению и температуре. Функция
    /// используется в формулах для PT-замыкания.
    /// @param options Передать {.deriv = true}, если необходимы производные
    dPdT energy_PT(double pressure, double temperature,
                   const EosOptions& options = {}) const final;

    /// @brief Аппроксимация уравнения состояния двучленным уравнением
    /// состояния в окрестности заданной плотности и давления.
    StiffenedGas stiffened_gas(double density, double pressure,
                               const EosOptions& options = {}) const final;

    /// @brief Минимальное значение давления, при котором УрС работает.
    double min_pressure() const final;

};

} // namespace zephyr::phys
