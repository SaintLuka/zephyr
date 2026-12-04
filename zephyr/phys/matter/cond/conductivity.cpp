#include <stdexcept>

#include <zephyr/phys/literals.h>
#include <zephyr/phys/matter/cond/conductivity.h>


namespace zephyr::phys {

Conductivity::Conductivity(double kappa)
    : kappa_(kappa) {
}

Conductivity::Conductivity(const std::string& name) {
    table_params(name);
}

double Conductivity::kappa(double temperature) const {
    return kappa_;
}

void Conductivity::table_params(const std::string& name) {
    if (name == "Air") {
        kappa_ = 0.022;
    }
    else if (name == "Water") {
        kappa_ = 0.6_W_mK;
    }
    else if (name == "Cu") {
        kappa_ = 401.0_W_mK;
    }
    else if (name == "Al") {
        kappa_ = 220.0_W_mK;
    }
    else if (name == "Fe") {
        kappa_ = 92.0_W_mK;
    }
    else if (name == "Pt") {
        kappa_ = 70.0_W_mK;
    }
    else {
        throw std::runtime_error("Unknown conductivity for '" + std::string(name) + "'");
    }
}

} // namespace zephyr::phys
