#include <zephyr/phys/matter/material.h>
#include <zephyr/phys/matter/eos/stiffened_gas.h>

namespace zephyr::phys {

const std::string &Material::tag() const {
    return tag_;
}

void Material::set_tag(const std::string &tag) {
    tag_ = tag;
}

void Material::add(Eos::Ref eos) {
    eos_ = eos;
}

void Material::add(Conductivity::Ref cond) {
    cond_ = cond;
}

void Material::add(Viscosity::Ref visc) {
    visc_ = visc;
}

void Material::add(Plasticity::Ref plast) {
    plast_ = plast;
}

void Material::operator+=(Eos::Ref eos) {
    eos_ = eos;
}

void Material::operator+=(Conductivity::Ref cond) {
    cond_ = cond;
}

void Material::operator+=(Viscosity::Ref visc) {
    visc_ = visc;
}

void Material::operator+=(Plasticity::Ref plast) {
    plast_ = plast;
}

double Material::density() const {
    return eos_->density();
}

dRdE Material::pressure_re(double density, double energy, const EosOptions &options) const {
    return eos_->pressure_re(density, energy, options);
}

dRdT Material::pressure_rT(double density, double temperature, const EosOptions &options) const {
    return eos_->pressure_rT(density, temperature, options);
}

dRdT Material::energy_rT(double density, double temperature, const EosOptions &options) const {
    return eos_->energy_rT(density, temperature, options);
}

double Material::sound_speed_re(double density, double energy, const EosOptions &options) const {
    return eos_->sound_speed_re(density, energy, options);
}

double Material::sound_speed_rP(double density, double pressure, const EosOptions &options) const {
    return eos_->sound_speed_rP(density, pressure, options);
}

double Material::energy_rP(double density, double pressure, const EosOptions &options) const {
    return eos_->energy_rP(density, pressure, options);
}

double Material::temperature_rP(double density, double pressure, const EosOptions &options) const {
    return eos_->temperature_rP(density, pressure, options);
}

dPdT Material::volume_PT(double pressure, double temperature, const EosOptions &options) const {
    return eos_->volume_PT(pressure, temperature, options);
}

dPdT Material::energy_PT(double pressure, double temperature, const EosOptions &options) const {
    return eos_->energy_PT(pressure, temperature, options);
}

StiffenedGas Material::stiffened_gas(double density, double pressure, const EosOptions &options) const {
    return eos_->stiffened_gas(density, pressure, options);
}

double Material::min_pressure() const {
    return eos_->min_pressure();
}

void Material::adjust_cv(double rho_ref, double P_ref, double T_ref) {
    return eos_->adjust_cv(rho_ref, P_ref, T_ref);
}

void Material::adjust_T0(double rho_ref, double P_ref, double T_ref) {
    return eos_->adjust_T0(rho_ref, P_ref, T_ref);
}

double Material::kappa(double temperature) const {
    return cond_->kappa(temperature);
}

double Material::kinematic_visc(double temperature) const {
    return visc_->kinematic_visc(temperature);
}

double Material::shear_visc(double temperature) const {
    return visc_->shear_visc(temperature);
}

double Material::volume_visc(double temperature) const {
    return visc_->volume_visc(temperature);
}

double Material::shear() const {
    return plast_->shear();
}

double Material::young() const {
    return plast_->young();
}

double Material::poisson() const {
    return plast_->poisson();
}

double Material::yield() const {
    return plast_->yield();
}

} // namespace zephyr::phys