#ifndef CHEMISTRY_COMPOSITION_H
#define CHEMISTRY_COMPOSITION_H

/* Number of nuclei per rho / proton_mass, including nuclei in molecules.
 * These are neither mass fractions nor ratios relative to hydrogen. */
typedef struct ChemistryComposition {
  double H_number_fraction;
  double He_number_fraction;
  double D_number_fraction;
  double C_number_fraction;
  double O_number_fraction;
} ChemistryComposition;

/* Legacy DEFAULT input. Z is in solar units. */
static inline ChemistryComposition chemistry_default_composition(double metallicity)
{
  ChemistryComposition c = {0.76, 0.0625, 2.25e-5, 0., 0.};
  c.C_number_fraction = c.H_number_fraction * 3.16e-4 * metallicity;
  c.O_number_fraction = c.H_number_fraction * 5.75e-4 * metallicity;
  return c;
}

#endif
