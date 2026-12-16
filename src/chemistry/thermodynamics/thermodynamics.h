#pragma once

#include "chemistry_constants.h"
#include "chemistry_types.h"


double chemistry_temperature(const double *abund, double gamma, double utherm_cgs, double helium);
double chemistry_gamma_from_abundances(const double *abund, double temperature, double helium);
double chemistry_molecular_weight(const double *abund, double helium);
static inline double chemistry_hydrogen_number_density(double rho_cgs, double H_number_fraction)
{
  return H_number_fraction * rho_cgs / PROTONMASS;
}
double compute_freefall_time(double rho_gas);
double chemistry_jeans_radius(double rho_cgs, double temperature,
                              double thermal_mass_in_proton_masses);
double get_core_radius(double rho_cgs, double temperature);
void update_thermodynamic_state(const ChemState *state, ChemThermodynamicState *thermodynamics, double helium);
