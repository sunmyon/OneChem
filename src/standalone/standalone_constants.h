#ifndef STANDALONE_CONSTANTS_H
#define STANDALONE_CONSTANTS_H

#include "../chemistry/physical_constants.h"

/* Historical constants used by the standalone collapse driver. */
#define STANDALONE_CMB_TEMPERATURE_0 2.73
#define STANDALONE_YEAR_IN_SECONDS 3.155815e7

#define GRAVITY 6.672e-8
#define BOLTZMANN CHEM_KB_CGS
#define STEFAN 5.6692e-5
#define GAMMA_MINUS1 0.6666666
#define C_LIGHT 2.9979e10
#define PLANCK CHEM_PLANCK_CGS
#define PROTONMASS CHEM_PROTON_MASS_CGS
#define ELECTRONMASS CHEM_ELECTRON_MASS_CGS
#define MAX_REAL_NUMBER 1.e30

#define HUBBLE 3.2407789e-18
#define RHOCRITICAL 1.8783e-29
#define OMEGA0 0.3086
#define OMEGALAMBDA 0.6914
#define OMEGABARYON 0.04825
#define H_PARAM 1.0


#endif
