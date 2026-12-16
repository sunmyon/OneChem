#pragma once

// Host composition selection. The host can set its own default before inclusion.
#ifndef ONECHEM_MODE
#define ONECHEM_MODE 0
#endif
#if ONECHEM_MODE == 1 || ONECHEM_MODE == 2
#ifndef CHEMISTRY_METALLICITY
#define CHEMISTRY_METALLICITY
#endif
#if ONECHEM_MODE == 2
#ifndef CHEMISTRY_SPECIES_CARBON_OXYGEN
#define CHEMISTRY_SPECIES_CARBON_OXYGEN
#endif
#elif defined(CHEMISTRY_SPECIES_CARBON_OXYGEN) || defined(CARBON_OXYGEN_CHEMISTRY)
#error "ONECHEM_MODE=ELEMENTS requires the C/O reaction network to be off"
#endif
#elif ONECHEM_MODE != 0
#error "ONECHEM_MODE must be 0 (FIXED), 1 (ELEMENTS) or 2 (SPECIES)"
#endif
