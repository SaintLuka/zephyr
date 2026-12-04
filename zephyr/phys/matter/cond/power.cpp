#include <cmath>
#include <zephyr/phys/matter/cond/power.h>

namespace zephyr::phys {

PowerConductivity::PowerConductivity(double kappa, double sigma)
    : kappa_(kappa), sigma_(sigma) {
}

PowerConductivity::PowerConductivity(const std::string& name) {
    if (name == "DT") {
        // Лучистая теплопроводность, вроде так
        sigma_ = 2.5;
        kappa_ = 1.84e-11;
    }
    else {
        throw std::runtime_error("Unknown PowerConductivity material '" + name + "'");
    }
}

double PowerConductivity::kappa(double temperature) const {
    return kappa_ * std::pow(temperature, sigma_);
}

} // namespace zephyr::phys
