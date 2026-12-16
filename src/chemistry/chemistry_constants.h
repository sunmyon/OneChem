#pragma once

#include "chemistry_build_config.h"

#define N_THREEBODY 1.0e14
#define N_EQCHEM 1.0e18

#ifndef T_CMB0
#define T_CMB0 2.728
#endif

#define eV_to_K 11606.0
#define eV_to_erg 1.60184e-12
#define eV_to_Hz 2.41838e14
#define eV_to_um_inv 0.80669
#define kJ_per_mol_to_eV 1.04e-2

#define Z_SUN 0.02
#define DUST_TO_GAS_MASS_RATIO 0.00934
#define STEFAN 5.6692e-5

#ifndef PROTONMASS
#define PROTONMASS 1.6726e-24
#endif

#ifndef BOLTZMANN
#define BOLTZMANN 1.3806e-16
#endif

#ifndef GRAVITY
#define GRAVITY 6.672e-8
#endif

#ifndef PLANCK
#define PLANCK 6.6262e-27
#endif

#ifndef ELECTRONMASS
#define ELECTRONMASS 9.10953e-28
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
