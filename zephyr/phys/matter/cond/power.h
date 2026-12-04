#pragma once

#include <memory>
#include <string>

namespace zephyr::phys {

/// @brief Степенная зависимость для теплопроводности, kappa = kappa_0 * T^sigma
class PowerConductivity {
public:
    /// @brief Умный указатель на класс
    using Ptr = std::shared_ptr<PowerConductivity>;
    using Ref = const std::shared_ptr<PowerConductivity>&;

    /// @brief Создание класса
    explicit PowerConductivity(double kappa, double sigma);

    /// @brief Конструктор для известных материалов
    explicit PowerConductivity(const std::string &name);

    /// @brief Создание умного указателя на класс
    template<typename... Args>
    static PowerConductivity::Ptr create(Args &&... args) {
        return std::make_shared<PowerConductivity>(std::forward<Args>(args)...);
    };

    /// @brief Коэффициент теплопроводности
    double kappa(double temperature = 0.0) const;

protected:
    /// @brief Параметры
    double kappa_, sigma_;
};

} // namespace zephyr::phys
