#include <string>
#include <stdexcept>
#include <cmath>

#include <zephyr/phys/literals.h>
#include <zephyr/phys/matter/eos/incompressible.h>

#include "stiffened_gas.h"

namespace zephyr::phys {

Incompressible::Incompressible(double rho0, double P0, double Cv, double T0)
    : P0(P0), Cv(Cv), T0(T0) {
    ref_density = rho0;
}

Incompressible::Incompressible(const std::string &name) {
    P0 = 0.0;
    T0 = 0.0;
    double rho0;
    // @formatter:off
    if (name == "Air") {
        rho0 = 1.16;
        Cv = 718.390;
    } else if (name == "Al") {
        rho0 = 2710.0;
        Cv = 865.0;
    } else if (name == "Cu") {
        rho0 = 8930.0;
        Cv = 392.0;
    } else if (name == "Fe") {
        rho0 = 7855.0;
        Cv = 441.0;
    } else if (name == "Ni") {
        rho0 = 8870.0;
        Cv = 435.0;
    } else if (name == "Pb") {
        rho0 = 11340.0;
        Cv = 121.0;
    } else if (name == "Ag") {
        rho0 = 10490.0;
        Cv = 227.0;
    } else if (name == "Pt") {
        rho0 = 21420.0;
        Cv = 130.0;
    } else if (name == "Ti") {
        rho0 = 4522.0;
        Cv = 218.0;
    } else if (name == "W") {
        rho0 = 19170.0;
        Cv = 132.0;
    } else if (name == "Zn") {
        rho0 = 7140.0;
        Cv = 369.0;
    } else if (name == "Zr") {
        rho0 = 6490.0;
        Cv = 280.0;
    } else {
        throw std::runtime_error("Unknown Incompressible material '" + name + "'");
    }
    // @formatter:on

    ref_density = rho0;
}

dRdE Incompressible::pressure_re(double rho, double eps, const EosOptions& options) const {
    return {P0, 0.0, 0.0};
}

dRdT Incompressible::pressure_rT(double rho, double T, const EosOptions& options) const {
    return {P0, 0.0, 0.0};
}

dRdP Incompressible::energy_rP(double rho, double P, const EosOptions& options) const {
    return {NAN};
}

dRdT Incompressible::energy_rT(double rho, double T, const EosOptions& options) const {
    return {Cv * (T - T0), 0.0, Cv};
}

double Incompressible::temperature_rP(double rho, double P, const EosOptions& options) const {
    return NAN;
}

double Incompressible::sound_speed_re(double rho, double eps, const EosOptions& options) const {
    return std::numeric_limits<double>::max();
}

double Incompressible::sound_speed_rP(double rho, double P, const EosOptions& options) const {
    return std::numeric_limits<double>::max();
}

dPdT Incompressible::volume_PT(double P, double T, const EosOptions& options) const {
    return {1.0 / ref_density, 0.0, 0.0};
}

dPdT Incompressible::energy_PT(double P, double T, const EosOptions& options) const {
    return {Cv * (T - T0), 0.0, Cv};
}

StiffenedGas Incompressible::stiffened_gas(double rho, double P, const EosOptions& options) const {
    throw std::runtime_error("Incompressible::stiffened_gas approximation doesn't exist");
}

double Incompressible::min_pressure() const {
    return P0;
}

} // namespace zephyr::phys