#pragma once

#include "chemistry_build_config.h"

#include "physical_constants.h"

#define N_THREEBODY 1.0e14
#define N_EQCHEM 1.0e18

#ifndef T_CMB0
#define T_CMB0 2.728
#endif

#define eV_to_K (CHEM_EV_ERG / CHEM_KB_CGS)
#define eV_to_erg CHEM_EV_ERG
#define eV_to_Hz CHEM_EV_HZ
#define eV_to_um_inv (CHEM_EV_HZ / 2.99792458e14)
#define kJ_per_mol_to_eV (1.e10 / (CHEM_AVOGADRO * CHEM_EV_ERG))

#define Z_SUN 0.02
#define DUST_TO_GAS_MASS_RATIO 0.00934
#define STEFAN 5.6692e-5

#ifndef PROTONMASS
#define PROTONMASS CHEM_PROTON_MASS_CGS
#endif

#ifndef BOLTZMANN
#define BOLTZMANN CHEM_KB_CGS
#endif

#ifndef GRAVITY
#define GRAVITY 6.672e-8
#endif

#ifndef PLANCK
#define PLANCK CHEM_PLANCK_CGS
#endif

#ifndef ELECTRONMASS
#define ELECTRONMASS CHEM_ELECTRON_MASS_CGS
#endif

#ifndef MAX_REAL_NUMBER
#define MAX_REAL_NUMBER 1.e30
#endif

static inline double dmax(double left, double right)
{
  return left > right ? left : right;
}

static inline double dmin(double left, double right)
{
  return left < right ? left : right;
}

#ifndef CLIGHT
#define CLIGHT CLIGHT_REAL
#endif
#ifndef CLIGHT_REAL
#define CLIGHT_REAL 2.99792458e10
#endif
#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif
