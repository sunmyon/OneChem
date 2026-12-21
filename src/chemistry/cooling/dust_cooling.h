#pragma once

#include "cooling_func.h"

typedef struct ChemistryDustTables ChemistryDustTables;


double dust_temperature(const ChemistryDustTables *tables, double rho_cgs,
                        double temperature, double radiation_temperature,
                        double dust_metallicity, double length,
                        double stellar_flux, struct opacities *opacities,
                        double *cooling_rate, int diagnostics_enabled);
double H2form_on_grains(double rho_cgs, double temperature, double dust_temperature, double dust_metallicity);
// Smoothly turn off both photoelectric heating and grain recombination cooling.
// TODO: derive the surviving grain fraction from dust composition and sublimation.
inline double dust_pe_weight(double dust_temperature)
{
  if(dust_temperature <= 950.) return 1.;
  if(dust_temperature >= 1000.) return 0.;
  const double x = (1000. - dust_temperature) / 50.;
  return x * x * (3. - 2. * x);
}

double dust_PEheating(double G0, double nH, double electron_abundance,
                      double temperature, double metallicity,
                      int diagnostics_enabled);
#if CHEMISTRY_DUST_COOLING


void chemistry_dust_opacities_from_tables(
    const ChemistryDustTables *tables, double temperature,
    double *kappa_rosseland, double *kappa_planck);
#endif
