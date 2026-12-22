/* Chemistry implementation split by responsibility. */
#include <stdio.h>
#include <string.h>
#include <math.h>

#include "chemistry_core.h"
#include "chemistry_constants.h"

#include "chemistry_types.h"
#include "cooling_func.h"
#include "forward_rates.h"
#include "partition.h"
#include "hydrogen_partition.hpp"
#include "reaction_network.h"
#include "thermodynamics.h"


double chemistry_temperature(const double *abund, double gamma, double utherm_cgs, double helium)
{
  double molecular_weight = chemistry_molecular_weight(abund, helium);
  double egyspec_to_temp  = (gamma-1.0)/BOLTZMANN * PROTONMASS * molecular_weight;

  return utherm_cgs * egyspec_to_temp;
}

double chemistry_gamma_from_abundances(const double *abund, double T_gas, double helium)
{
  // All particle counts, including helium, are per rho / proton mass.
  double x_other = abund[sHI] + abund[sHII] + abund[sHM] + helium + abund[sELEC];
#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  x_other += abund[sCI] + abund[sCII] + abund[sCO] + abund[sCO2] +
             abund[sOI] + abund[sOH] + abund[sH2O] + abund[sO2];
#endif
  const double x_H2 = abund[sH2I];

  double x = 6100.0/T_gas;

  double gamma_H2_minus1_inv;
#if CHEMISTRY_H2_ROTATIONAL_GAMMA
  // The rotational fit includes translation and approaches 5/2 at high T.
  // Evaluate the vibrational contribution with negative exponents at low T.
  const double cv_rot = 1./(0.133333333333 * tanh((2.08661-log10(T_gas))*4.165) + 0.533333333333);
  const double denom = -expm1(-x);
  const double cv_vib = x*x * exp(-x) / (denom*denom);
  gamma_H2_minus1_inv = cv_rot + cv_vib;
#else
  if(x > 100.0)
    gamma_H2_minus1_inv = 2.5;
  else
    gamma_H2_minus1_inv = 0.5*(5.0 + 2.0*x*x * exp(x)/(exp(x)-1.0)/(exp(x)-1.0));
#endif

  const double gamma = 1.0 + (x_other + x_H2) /
      (1.5 * x_other + gamma_H2_minus1_inv * x_H2);

  if(gamma > 1.8 || gamma < 1.2){
    printf("Gamma odd![chemistry] gamma=%g T_gas=%g\n", gamma, T_gas);
    fflush(stdout);
  }

  return gamma;
}

double chemistry_molecular_weight(const double *abund, double helium){
  double sum_fraction = 0.0;
  for(int species = 0; species < sSTORED_END; species++)
    sum_fraction += abund[species];

  /* Without an evolved He network, helium remains a fixed neutral particle
   * reservoir and therefore is not represented in abund[]. */
#ifndef CHEMISTRY_SPECIES_HELIUM
  sum_fraction += helium;
#endif

  return 1.0 / sum_fraction;
}

double compute_freefall_time(double rho_gas){
  return sqrt(3.0*M_PI/32.0/GRAVITY/rho_gas);
}

double chemistry_jeans_radius(double rho_cgs, double T_gas,
                              double thermal_mass_in_proton_masses)
{
#ifdef CHEMISTRY_JEANS_TEMPERATURE_MAX
  if(T_gas > CHEMISTRY_JEANS_TEMPERATURE_MAX)
    T_gas = CHEMISTRY_JEANS_TEMPERATURE_MAX;
#endif

  return 0.5 * M_PI *
         sqrt(BOLTZMANN * T_gas / PROTONMASS /
              thermal_mass_in_proton_masses) /
         sqrt(GRAVITY * rho_cgs);
}

double get_core_radius(double rho_cgs, double T_gas){
  return chemistry_jeans_radius(rho_cgs, T_gas, 1.2);
}

void update_thermodynamic_state(const ChemState *state, ChemThermodynamicState *thermodynamics, double helium)
{
  thermodynamics->molecular_weight = chemistry_molecular_weight(state->abund, helium);
  thermodynamics->temperature = state->utherm_cgs * (state->gamma - 1.0) *
      PROTONMASS * thermodynamics->molecular_weight / BOLTZMANN;
}

// LTE excitation is part of the stored specific energy in the Saha regime.
// Retain the host's P = (gamma-1) rho u convention. Do not count excitation
// as translational pressure or add another term to the reaction heating.
double chemistry_energy_gamma(const double *a, double t, double he, double rho, double excitation)
{
  const double g = chemistry_gamma_from_abundances(a,t,he);
#ifdef CHEMISTRY_SAHA
  const double n = rho/PROTONMASS;
  if(n > N_EQCHEM) {
    if(excitation < 0.)
      excitation = hydrogen::evaluate_state(t,n,a,he).excitation;
    const double extra = a[sHI]*chemistry_molecular_weight(a,he)*excitation/(BOLTZMANN*t);
    return 1. + 1./(1./(g-1.) + extra);
  }
#endif
  return g;
}

bool chemistry_invert_dense_energy(ChemState &s, double rho, double he)
{
  // Fixed composition, with u(T) >= 3 kT / (2 mu m_p) for the H/He gas.
  const double scale = s.utherm_cgs*PROTONMASS*chemistry_molecular_weight(s.abund,he)/BOLTZMANN;
  double lo=0., hi=scale;
  double t=(s.gamma-1.)*scale;
  double last_t=0., last_residual=0.;
  for(int i=0; i<64; ++i) {
    const double g=chemistry_energy_gamma(s.abund,t,he,rho);
    const double target=(g-1.)*scale;
    if(!isfinite(target) || !(target>0.)) return false;
    if(fabs(target-t)<1.e-11*t) {
      s.gamma=g;
      return true;
    }
    if(t>target) hi=t;
    else lo=t;
    // Safeguarded secant for the density-dependent caloric equation.
    const double residual=t-target;
    const double trial=(i>0 && residual!=last_residual) ?
        t-residual*(t-last_t)/(residual-last_residual) : target;
    last_t=t;
    last_residual=residual;
    t=(i<10 && trial>lo && trial<hi) ? trial : .5*(lo+hi);
  }
  return false;
}
