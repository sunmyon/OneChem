#include <array>
#include <float.h>
#include <math.h>
#include <string.h>

#include "chemistry_constants.h"
#include "species.h"
#include "chemistry_core.h"

#define CHEM_DEFINE_SPECIES(symbol, name_, charge_, h_, he_, d_, c_, o_) \
  {name_, charge_, {h_, he_, d_, c_, o_}},

static const ChemSpeciesDefinition species_definitions[N_SP] = {
  CHEM_SPECIES_LIST(CHEM_DEFINE_SPECIES)
};

#undef CHEM_DEFINE_SPECIES

#define CHEM_RESERVOIR_ENUM(symbol) s##symbol,
static const enum SPECIES hydrogen_reservoirs[] = {
  CHEM_HYDROGEN_RESERVOIRS(CHEM_RESERVOIR_ENUM)
};
static const enum SPECIES hydrogen_random_partition[] = {
  CHEM_HYDROGEN_RANDOM_PARTITION(CHEM_RESERVOIR_ENUM)
};
#ifdef CHEMISTRY_SPECIES_HELIUM
static const enum SPECIES helium_reservoirs[] = {
  CHEM_HELIUM_RESERVOIRS(CHEM_RESERVOIR_ENUM)
};
static const enum SPECIES helium_random_partition[] = {
  CHEM_HELIUM_RANDOM_PARTITION(CHEM_RESERVOIR_ENUM)
};
#endif
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
static const enum SPECIES deuterium_reservoirs[] = {
  CHEM_DEUTERIUM_RESERVOIRS(CHEM_RESERVOIR_ENUM)
};
static const enum SPECIES deuterium_random_partition[] = {
  CHEM_DEUTERIUM_RANDOM_PARTITION(CHEM_RESERVOIR_ENUM)
};
#endif
#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
static const enum SPECIES carbon_reservoirs[] = {
  CHEM_CARBON_RESERVOIRS(CHEM_RESERVOIR_ENUM)
};
static const enum SPECIES oxygen_reservoirs[] = {
  CHEM_OXYGEN_RESERVOIRS(CHEM_RESERVOIR_ENUM)
};
#endif
#undef CHEM_RESERVOIR_ENUM

#define CHEM_DEFINE_ELEMENT_CONSERVATION( \
    element_, upper_factor_, reservoirs_, newton_count_, \
    random_species_, random_count_, normalization_, fallback_) \
  {element_, upper_factor_, reservoirs_, \
   sizeof(reservoirs_) / sizeof(reservoirs_[0]), newton_count_, \
   random_species_, random_count_, \
   normalization_, fallback_},
const ChemElementConservationDefinition chemistry_element_conservation[] = {
  CHEM_ELEMENT_CONSERVATION_LIST(CHEM_DEFINE_ELEMENT_CONSERVATION)
};
#undef CHEM_DEFINE_ELEMENT_CONSERVATION

const size_t chemistry_element_conservation_count =
    sizeof(chemistry_element_conservation) /
    sizeof(chemistry_element_conservation[0]);

#define CHEM_DEFINE_SPECIES_INITIALIZATION( \
    symbol, floor_, mean_, upper_, ionization_, floor_guess_) \
  table[s##symbol] = {floor_, mean_, upper_, ionization_, floor_guess_};
static constexpr auto species_initialization = [] {
  std::array<ChemSpeciesInitialization, N_SP> table{};
  CHEM_SPECIES_INITIALIZATION_LIST(CHEM_DEFINE_SPECIES_INITIALIZATION)
  return table;
}();
const ChemSpeciesInitialization *const chemistry_species_initialization = species_initialization.data();
#undef CHEM_DEFINE_SPECIES_INITIALIZATION

#define CHEM_DEFINE_RANDOM_PARTITION(element_) \
  {CHEM_RANDOM_INITIALIZE_ELEMENT_PARTITION, element_, sEND, 0.0, 0.0},
#define CHEM_DEFINE_RANDOM_LOG(symbol, minimum_, maximum_) \
  {CHEM_RANDOM_INITIALIZE_LOG_SPECIES, CHEM_ELEMENT_COUNT, s##symbol, \
   minimum_, maximum_},
const ChemRandomInitialization chemistry_random_initialization[] = {
  CHEM_RANDOM_INITIALIZATION_LIST(CHEM_DEFINE_RANDOM_PARTITION,
                                  CHEM_DEFINE_RANDOM_LOG)
};
#undef CHEM_DEFINE_RANDOM_LOG
#undef CHEM_DEFINE_RANDOM_PARTITION

const size_t chemistry_random_initialization_count =
    sizeof(chemistry_random_initialization) /
    sizeof(chemistry_random_initialization[0]);

const ChemSpeciesDefinition *chemistry_species_definition(enum SPECIES species)
{
  if(species < 0 || species >= sEND)
    return NULL;
  return &species_definitions[species];
}

int chemistry_species_from_name(const char *name, enum SPECIES *species)
{
  for(int candidate = 0; candidate < sEND; candidate++) {
    if(strcmp(name, species_definitions[candidate].name) == 0) {
      *species = static_cast<SPECIES>(candidate);
      return 1;
    }
  }
  return 0;
}

double chemistry_net_charge(const double *abundance)
{
  double charge = 0.0;

  for(int species = 0; species < N_SP; species++)
    charge += species_definitions[species].charge * abundance[species];

  return charge;
}

double chemistry_neutral_electron_abundance(const double *abundance)
{
  double electron = 0.0;

  for(int species = 0; species < N_SP; species++)
    if(species != sELEC)
      electron += species_definitions[species].charge * abundance[species];

  return electron;
}

/* Gas-phase C and O are independent of the metallicity used for dust and
 * tabulated cooling. Count nuclei in the input, including mixed molecules. */
double chemistry_element_budget(const ChemElementConservationDefinition *element,
                                const double *initial_per_h,
                                ChemistryComposition composition)
{
  if(element->element == CHEM_ELEMENT_HE)
    return composition.He_number_fraction / composition.H_number_fraction;
  if(element->element == CHEM_ELEMENT_D)
    return composition.D_number_fraction / composition.H_number_fraction;
  if(element->element == CHEM_ELEMENT_H)
    return 1.0;

  double total = 0.0;
  for(int j = 0; j < TGCHEM_NUM_ABUNDANCES; ++j)
    total += species_definitions[j].nuclei[element->element] * initial_per_h[j];
  return total;
}

void chemistry_explicit_enforce_constraints(const double *initial_per_h,
                                            double *abundance,
                                            ChemistryComposition composition)
{
  double element_total[CHEM_ELEMENT_COUNT] = {0.0};
  double element_content[CHEM_ELEMENT_COUNT] = {0.0};
  double element_scale[CHEM_ELEMENT_COUNT] = {1.0, 1.0, 1.0, 1.0, 1.0};

  for(size_t index = 0; index < chemistry_element_conservation_count; index++){
    const ChemElementConservationDefinition *element =
        &chemistry_element_conservation[index];
    element_total[element->element] = composition.H_number_fraction *
        chemistry_element_budget(element, initial_per_h, composition);
  }

  /* Conservation is a property of the compiled network, not of the chosen
   * explicit update order. Include both evolved and algebraic intermediates. */
  for(int species = 0; species < N_SP; species++) {
    const ChemSpeciesDefinition *definition = &species_definitions[species];
    double species_abundance = abundance[species];

    if(definition->nuclei[CHEM_ELEMENT_H] > 0 &&
       definition->nuclei[CHEM_ELEMENT_C] == 0 &&
       definition->nuclei[CHEM_ELEMENT_O] == 0)
      element_content[CHEM_ELEMENT_H] +=
          definition->nuclei[CHEM_ELEMENT_H] * species_abundance;

    element_content[CHEM_ELEMENT_HE] +=
        definition->nuclei[CHEM_ELEMENT_HE] * species_abundance;
    element_content[CHEM_ELEMENT_D] +=
        definition->nuclei[CHEM_ELEMENT_D] * species_abundance;
    element_content[CHEM_ELEMENT_C] +=
        definition->nuclei[CHEM_ELEMENT_C] * species_abundance;
  }

  for(int element = CHEM_ELEMENT_H; element <= CHEM_ELEMENT_C; element++)
    if(element_content[element] > 0.0)
      element_scale[element] =
          element_total[element] / element_content[element];

  for(int species = 0; species < N_SP; species++) {
    const ChemSpeciesDefinition *definition = &species_definitions[species];

    if(definition->nuclei[CHEM_ELEMENT_H] > 0 &&
       definition->nuclei[CHEM_ELEMENT_D] == 0 &&
       definition->nuclei[CHEM_ELEMENT_C] == 0 &&
       definition->nuclei[CHEM_ELEMENT_O] == 0)
      abundance[species] *= element_scale[CHEM_ELEMENT_H];

    if(definition->nuclei[CHEM_ELEMENT_HE] > 0)
      abundance[species] *= element_scale[CHEM_ELEMENT_HE];

    if(definition->nuclei[CHEM_ELEMENT_D] > 0)
      abundance[species] *= element_scale[CHEM_ELEMENT_D];

    if(definition->nuclei[CHEM_ELEMENT_C] > 0)
      abundance[species] *= element_scale[CHEM_ELEMENT_C];
  }

  double oxygen_in_carbon = 0.0;
  double oxygen_only_content = 0.0;

  for(int species = 0; species < N_SP; species++) {
    const ChemSpeciesDefinition *definition = &species_definitions[species];
    double oxygen_content =
        definition->nuclei[CHEM_ELEMENT_O] * abundance[species];

    if(definition->nuclei[CHEM_ELEMENT_C] > 0)
      oxygen_in_carbon += oxygen_content;
    else
      oxygen_only_content += oxygen_content;
  }

  if(oxygen_only_content > 0.0 &&
     element_total[CHEM_ELEMENT_O] >= oxygen_in_carbon)
    element_scale[CHEM_ELEMENT_O] =
        (element_total[CHEM_ELEMENT_O] - oxygen_in_carbon) /
        oxygen_only_content;

  for(int species = 0; species < N_SP; species++) {
    const ChemSpeciesDefinition *definition = &species_definitions[species];

    if(definition->nuclei[CHEM_ELEMENT_O] > 0 &&
       definition->nuclei[CHEM_ELEMENT_C] == 0)
      abundance[species] *= element_scale[CHEM_ELEMENT_O];
  }

  abundance[sELEC] = chemistry_neutral_electron_abundance(abundance);
}

/* Adapted from sink-wind-feedback 874ab26672. All family membership,
 * stoichiometric weights and charges come from the shared species metadata. */
static ChemistryStatus normalize_family(double *a, ChemElement element,
                                         double target, ChemElement exclude = CHEM_ELEMENT_COUNT)
{
  double total = 0.0;
  int present = 0;
  for(int j = 0; j < TGCHEM_NUM_ABUNDANCES; j++) {
    const ChemSpeciesDefinition *sp = chemistry_species_definition(static_cast<SPECIES>(j));
    if(!sp->nuclei[element] || (exclude != CHEM_ELEMENT_COUNT && sp->nuclei[exclude]))
      continue;
    present = 1;
    total += sp->nuclei[element] * a[j];
  }
  if(!present)
    return CHEMISTRY_STATUS_OK;
  if(!isfinite(total) || !isfinite(target))
    return CHEMISTRY_STATUS_INVALID_ARGUMENT;
  if(total == target)
    return CHEMISTRY_STATUS_OK;
  if(total == 0.0 && target > 0.0)
    return CHEMISTRY_STATUS_INCOMPATIBLE_STATE;
  for(int j = 0; j < TGCHEM_NUM_ABUNDANCES; j++) {
    const ChemSpeciesDefinition *sp = chemistry_species_definition(static_cast<SPECIES>(j));
    if(sp->nuclei[element] && !(exclude != CHEM_ELEMENT_COUNT && sp->nuclei[exclude]))
      a[j] = total > 0.0 ? (a[j] / total) * target : 0.0;
  }
  return CHEMISTRY_STATUS_OK;
}

ChemistryStatus chemistry_normalize_abundances(double *abundance, size_t count,
                                               const ChemistryComposition &c)
{
  if(!abundance || count != TGCHEM_NUM_ABUNDANCES ||
     !isfinite(c.C_number_fraction + c.O_number_fraction) ||
     c.C_number_fraction < 0. || c.O_number_fraction < 0.)
    return CHEMISTRY_STATUS_INVALID_ARGUMENT;
  double corrected[TGCHEM_NUM_ABUNDANCES];
  memcpy(corrected, abundance, sizeof(corrected));
  /* Electrons are dependent; replace them from ionic charge below. */
  for(int j = 0; j < TGCHEM_NUM_ABUNDANCES; j++)
    if(j != sELEC && (!isfinite(corrected[j]) || corrected[j] < 0.0))
      return CHEMISTRY_STATUS_INVALID_ARGUMENT;

  ChemistryStatus status = normalize_family(corrected, CHEM_ELEMENT_HE, c.He_number_fraction);
  if(status != CHEMISTRY_STATUS_OK) return status;
  status = normalize_family(corrected, CHEM_ELEMENT_D, c.D_number_fraction);
  if(status != CHEMISTRY_STATUS_OK) return status;
#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  status = normalize_family(corrected, CHEM_ELEMENT_C, c.C_number_fraction);
  if(status != CHEMISTRY_STATUS_OK) return status;

  /* Carbon-bearing species keep their common scale. Subtract ALL their
   * oxygen before scaling oxygen species without carbon. */
  double oxygen_in_carbon = 0.0;
  for(int j = 0; j < TGCHEM_NUM_ABUNDANCES; j++) {
    const ChemSpeciesDefinition *sp = chemistry_species_definition(static_cast<SPECIES>(j));
    if(sp->nuclei[CHEM_ELEMENT_C])
      oxygen_in_carbon += sp->nuclei[CHEM_ELEMENT_O] * corrected[j];
  }
  const double oxygen_target = c.O_number_fraction;
  double oxygen_remaining = oxygen_target - oxygen_in_carbon;
  if(!isfinite(oxygen_remaining)) return CHEMISTRY_STATUS_INVALID_ARGUMENT;
  if(oxygen_remaining < -32.0 * DBL_EPSILON * oxygen_target)
    return CHEMISTRY_STATUS_INCOMPATIBLE_STATE;
  /* Retain upstream's roundoff-only tolerance, not a species floor. */
  if(oxygen_remaining < 0.0) oxygen_remaining = 0.0;
  status = normalize_family(corrected, CHEM_ELEMENT_O, oxygen_remaining, CHEM_ELEMENT_C);
  if(status != CHEMISTRY_STATUS_OK) return status;
#endif

  double net_charge = 0.0;
  for(int j = 0; j < TGCHEM_NUM_ABUNDANCES; j++)
    if(j != sELEC)
      net_charge += chemistry_species_definition(static_cast<SPECIES>(j))->charge * corrected[j];
  if(!isfinite(net_charge) || net_charge < 0.0)
    return CHEMISTRY_STATUS_INCOMPATIBLE_STATE;
  corrected[sELEC] = net_charge;
  memcpy(abundance, corrected, sizeof(corrected));
  return CHEMISTRY_STATUS_OK;
}

/* Use the same stoichiometry on both sides of the host boundary. Only
 * evolved elements can be recovered by summing the species array. */
ChemistryComposition chemistry_collect_composition(const ChemEnvironment &env,
                                                    const ChemState &state, int count)
{
  double totals[CHEM_ELEMENT_COUNT] = {};
  for(int j = 0; j < count; ++j) {
    if(j == sELEC) continue;
    for(int k = 0; k < CHEM_ELEMENT_COUNT; ++k)
      totals[k] += species_definitions[j].nuclei[k] * state.abund[j];
  }
  ChemistryComposition c = env.composition;
  c.H_number_fraction = totals[CHEM_ELEMENT_H];
#ifdef CHEMISTRY_SPECIES_HELIUM
  c.He_number_fraction = totals[CHEM_ELEMENT_HE];
#endif
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
  c.D_number_fraction = totals[CHEM_ELEMENT_D];
#endif
#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  c.C_number_fraction = totals[CHEM_ELEMENT_C];
  c.O_number_fraction = totals[CHEM_ELEMENT_O];
#endif
  return c;
}

ChemistryStatus chemistry_apply_element_totals(const ChemistryComposition &c, ChemState &state)
{
#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  // An active C/O network needs an explicit partition, including molecules.
  (void)c;
  (void)state;
  return CHEMISTRY_STATUS_INCOMPATIBLE_STATE;
#else
#ifndef CHEMISTRY_METALLICITY
  if(c.C_number_fraction > 0. || c.O_number_fraction > 0.)
    return CHEMISTRY_STATUS_INCOMPATIBLE_STATE;
#endif
  ChemistryStatus status = normalize_family(state.abund, CHEM_ELEMENT_HE, c.He_number_fraction);
  if(status != CHEMISTRY_STATUS_OK) return status;
  status = normalize_family(state.abund, CHEM_ELEMENT_D, c.D_number_fraction);
  if(status != CHEMISTRY_STATUS_OK) return status;

  // HD is already fixed by the D budget. Allocate only the remaining H.
  double hydrogen = c.H_number_fraction;
  for(int j = 0; j < TGCHEM_NUM_ABUNDANCES; ++j) {
    const auto *n = species_definitions[j].nuclei;
    if(n[CHEM_ELEMENT_D]) hydrogen -= n[CHEM_ELEMENT_H] * state.abund[j];
  }
  if(hydrogen < 0.) return CHEMISTRY_STATUS_INCOMPATIBLE_STATE;
  status = normalize_family(state.abund, CHEM_ELEMENT_H, hydrogen, CHEM_ELEMENT_D);
  if(status != CHEMISTRY_STATUS_OK) return status;
  return CHEMISTRY_STATUS_OK;
#endif
}
