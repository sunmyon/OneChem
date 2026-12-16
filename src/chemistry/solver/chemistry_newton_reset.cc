#include "chemistry_newton_reset.h"
#include "chemistry_constants.h"
#include "species.h"

#include <math.h>
#include <stdint.h>
#include <string.h>

#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
static void chemistry_newton_apply_carbon_oxygen_corner_reset(
    ChemNewtonResetIndex reset, const ChemistryComposition &composition, double *abundance);
#endif

static uint64_t chemistry_random_u64(uint64_t *state)
{
  uint64_t value = (*state += UINT64_C(0x9e3779b97f4a7c15));
  value = (value ^ (value >> 30)) * UINT64_C(0xbf58476d1ce4e5b9);
  value = (value ^ (value >> 27)) * UINT64_C(0x94d049bb133111eb);

  return value ^ (value >> 31);
}

static double chemistry_random_unit(uint64_t *state)
{
  return (chemistry_random_u64(state) >> 11) * 0x1.0p-53;
}

static double chemistry_random_weight(uint64_t *state)
{
  return 1.e-12 + chemistry_random_unit(state);
}

static void chemistry_random_partition(uint64_t *random_state, int count,
                                       const double *multiplicity, double total,
                                       double *values)
{
  double weights[4];
  double normalization = 0.0;

  for(int index = 0; index < count; index++){
    weights[index] = chemistry_random_weight(random_state);
    normalization += multiplicity[index] * weights[index];
  }

  for(int index = 0; index < count; index++)
    values[index] = total * weights[index] / normalization;
}

static double chemistry_random_fraction(uint64_t *random_state)
{
  double first = chemistry_random_weight(random_state);
  double second = chemistry_random_weight(random_state);

  return first / (first + second);
}

static double chemistry_random_log_value(uint64_t *random_state,
                                         double minimum, double maximum)
{
  return exp(log(minimum) +
             chemistry_random_unit(random_state) * log(maximum / minimum));
}

static int chemistry_randomize_newton_guess(
    double nH, const ChemistryComposition &composition, double *abundance, const ChemRates *rates,
    const ChemConservationSystem *conservation, uint64_t *random_state)
{
  const double unit_multiplicity[4] = {1.0, 1.0, 1.0, 1.0};
  const double oxygen_multiplicity[4] = {1.0, 1.0, 1.0, 2.0};
  double multiplicity[CHEM_MAX_RANDOM_PARTITION_SPECIES];
  double values[CHEM_MAX_RANDOM_PARTITION_SPECIES];

  for(size_t operation_index = 0;
      operation_index < chemistry_random_initialization_count;
      operation_index++){
    const ChemRandomInitialization *operation =
        &chemistry_random_initialization[operation_index];

    if(operation->kind == CHEM_RANDOM_INITIALIZE_LOG_SPECIES){
      double maximum = operation->maximum;
      if(chemistry_species_definition(operation->species)->nuclei[CHEM_ELEMENT_D])
        maximum *= composition.D_number_fraction / composition.H_number_fraction;
      abundance[operation->species] = maximum > 0.0 ?
          chemistry_random_log_value(random_state, operation->minimum, maximum) : 0.0;
      continue;
    }

    const ChemElementConservationDefinition *element = NULL;

    for(size_t element_index = 0;
        element_index < chemistry_element_conservation_count; element_index++){
      if(chemistry_element_conservation[element_index].element ==
         operation->element){
        element = &chemistry_element_conservation[element_index];
        break;
      }
    }

    if(element == NULL)
      continue;

    int count = element->random_partition_species_count;
    const double total = chemistry_element_budget(element, abundance, composition);

    for(int index = 0; index < count; index++){
      enum SPECIES species = element->random_partition_species[index];
      multiplicity[index] =
          chemistry_species_definition(static_cast<SPECIES>(species))->nuclei[element->element];
    }

    chemistry_random_partition(random_state, count, multiplicity, total,
                               values);

    for(int index = 0; index < count; index++)
      abundance[element->random_partition_species[index]] = values[index];
  }

#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  double carbon_left = composition.C_number_fraction / composition.H_number_fraction;
  double oxygen_left = composition.O_number_fraction / composition.H_number_fraction;

  abundance[sCO2] = dmin(carbon_left, 0.5 * oxygen_left) *
                    chemistry_random_fraction(random_state);
  carbon_left -= abundance[sCO2];
  oxygen_left -= 2.0 * abundance[sCO2];

  abundance[sCO] = dmin(carbon_left, oxygen_left) *
                   chemistry_random_fraction(random_state);
  carbon_left -= abundance[sCO];
  oxygen_left -= abundance[sCO];

  chemistry_random_partition(random_state, 2, unit_multiplicity, carbon_left,
                             values);
  abundance[sCI] = values[0];
  abundance[sCII] = values[1];

  chemistry_random_partition(random_state, 4, oxygen_multiplicity, oxygen_left,
                             values);
  abundance[sOI] = values[0];
  abundance[sOH] = values[1];
  abundance[sH2O] = values[2];
  abundance[sO2] = values[3];
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
  abundance[sCOII] = abundance[sCH] = abundance[sCH2] = 0.0;
  abundance[sOII] = abundance[sOHII] = abundance[sH2OII] = 0.0;
  abundance[sH3OII] = abundance[sO2II] = 0.0;
#endif
#endif

  return (conservation)->update_algebraic(nH, abundance, rates);
}

uint64_t chemistry_newton_random_seed(double nH, double temperature, double dt)
{
  uint64_t seed = UINT64_C(0x6a09e667f3bcc909);
  uint64_t value_bits;

  memcpy(&value_bits, &nH, sizeof(value_bits));
  seed ^= value_bits;
  memcpy(&value_bits, &temperature, sizeof(value_bits));
  seed ^= value_bits + UINT64_C(0x9e3779b97f4a7c15);
  memcpy(&value_bits, &dt, sizeof(value_bits));
  seed ^= value_bits + UINT64_C(0x3c6ef372fe94f82b);

  return seed;
}

int chemistry_find_random_newton_guess(
    double nH, const ChemistryComposition &composition, const double *initial_abundance,
    double *abundance, const ChemRates *rates,
    const ChemConservationSystem *conservation, uint64_t *random_state,
    int *iteration, int max_iterations, int *random_attempt_count)
{
  while(*iteration < max_iterations){
    memcpy(abundance, initial_abundance, N_SP * sizeof(*abundance));
    (*iteration)++;
    (*random_attempt_count)++;

    if(chemistry_randomize_newton_guess(nH, composition, abundance, rates,
                                        conservation, random_state))
      return 1;
  }

  return 0;
}

void chemistry_newton_apply_deterministic_reset(ChemNewtonResetIndex reset,
                                                const ChemistryComposition &composition,
                                                const double *initial_abundance,
                                                double *abundance) {
  if(reset <= CHEM_NEWTON_RESET_NONE || reset > CHEM_NEWTON_RESET_LAST)
    return;

#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  const double carbon_per_H = composition.C_number_fraction / composition.H_number_fraction;
  const double oxygen_per_H = composition.O_number_fraction / composition.H_number_fraction;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
  const double deuterium_per_H = composition.D_number_fraction / composition.H_number_fraction;
#endif
  memcpy(abundance, initial_abundance, N_SP * sizeof(*abundance));
#else
  (void)composition;
  (void)initial_abundance;
#endif

  switch(reset){
#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  case CHEM_NEWTON_RESET_INITIAL_H2: {
    abundance[sHII] = 0.0;
    abundance[sH2I] = 0.5 * (1.0 - abundance[sHI]);
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDII] = 0.0;
    abundance[sHDI] = deuterium_per_H - abundance[sDI];
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z1_T3127: {
    /* Root basin found for the saved Z=1, T=3127 K non-equilibrium
     * intermediate failure; C/O entries are fractions of the cell budgets. */
    abundance[sELEC] = 0.25179906689485865;
    abundance[sHI] = 0.21111795614880233;
    abundance[sHII] = 0.25179091941005283;
    abundance[sH2I] = 0.268540173142787;
    abundance[sHM] = 2.8871723966669333e-7;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.54309607669830551 * deuterium_per_H;
    abundance[sDII] = 0.26913913214498086 * deuterium_per_H;
    abundance[sHDI] = 0.1877647911567136 * deuterium_per_H;
#endif
    abundance[sCI] = 0.075792532823557593 * carbon_per_H;
    abundance[sCII] = 0.0014818582664731992 * carbon_per_H;
    abundance[sCO] = 0.045082348299026111 * carbon_per_H;
    abundance[sCO2] = 0.87764326061094311 * carbon_per_H;
    abundance[sOI] = 0.0001333161463272126 * oxygen_per_H;
    abundance[sOH] = 0.002815700386215151 * oxygen_per_H;
    abundance[sH2O] = 0.0028796387434807005 * oxygen_per_H;
    abundance[sO2] = 0.0023756177805899889 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = abundance[sCH] = abundance[sCH2] = 0.0;
    abundance[sOII] = abundance[sOHII] = abundance[sH2OII] = 0.0;
    abundance[sH3OII] = abundance[sO2II] = 0.0;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z0P01_T32465: {
    /* High-temperature basin found for the saved z=5, Z=0.01,
     * T=32465 K non-equilibrium intermediate failure. */
    abundance[sELEC] = 0.99990537140681268;
    abundance[sHI] = 1.2607213620080047e-4;
    abundance[sHII] = 0.99987311647556509;
    abundance[sH2I] = 1.75285745333539e-15;
    abundance[sHM] = 2.0672061115436203e-12;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.0001262393121221145 * deuterium_per_H;
    abundance[sDII] = 0.99987376068787415 * deuterium_per_H;
    abundance[sHDI] = 3.7339958981773845e-15 * deuterium_per_H;
#endif
    abundance[sCI] = 0.31314674682202875 * carbon_per_H;
    abundance[sCII] = 9.6976997245660805e-11 * carbon_per_H;
    abundance[sCO] = 0.39384395749905632 * carbon_per_H;
    abundance[sCO2] = 0.29300923266058115 * carbon_per_H;
    abundance[sOI] = 3.951987014401847e-05 * oxygen_per_H;
    abundance[sOH] = 8.7503489309017067e-15 * oxygen_per_H;
    abundance[sH2O] = 1.099859675541327e-15 * oxygen_per_H;
    abundance[sO2] = 1.0772049437907945e-14 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 3.9734915861090063e-26 * carbon_per_H;
    abundance[sCH] = 6.2921355661699004e-08 * carbon_per_H;
    abundance[sCH2] = 1.1826665404792955e-15 * carbon_per_H;
    abundance[sOII] = 0.32035157218644156 * oxygen_per_H;
    abundance[sOHII] = 0.14111060253261354 * oxygen_per_H;
    abundance[sH2OII] = 2.2793095932828756e-16 * oxygen_per_H;
    abundance[sH3OII] = 5.1430662743180427e-22 * oxygen_per_H;
    abundance[sO2II] = 2.9254361546667173e-15 * oxygen_per_H;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z0P1_T34463: {
    /* High-temperature root found for the saved z=20, Z=0.1,
     * T=34463 K non-equilibrium intermediate failure. */
    abundance[sELEC] = 1.00003264289242;
    abundance[sHI] = 1.03013406908217e-5;
    abundance[sHII] = 0.99998204201121632;
    abundance[sH2I] = 1.2172160777026613e-17;
    abundance[sHM] = 1.1701898781268036e-14;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 1.0314282122148105e-05 * deuterium_per_H;
    abundance[sDII] = 0.99998968571785918 * deuterium_per_H;
    abundance[sHDI] = 1.8655894176631201e-14 * deuterium_per_H;
#endif
    abundance[sCI] = 0.39866983806601153 * carbon_per_H;
    abundance[sCII] = 2.6271781728064824e-10 * carbon_per_H;
    abundance[sCO] = 0.047471760325524789 * carbon_per_H;
    abundance[sCO2] = 0.55385812244828259 * carbon_per_H;
    abundance[sOI] = 2.3583908660939163e-06 * oxygen_per_H;
    abundance[sOH] = 3.7137174601723689e-10 * oxygen_per_H;
    abundance[sH2O] = 1.1097252459056179e-14 * oxygen_per_H;
    abundance[sO2] = 1.8150973306116608e-14 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 5.3626289894776788e-11 * carbon_per_H;
    abundance[sCH] = 2.5497682809162557e-07 * carbon_per_H;
    abundance[sCH2] = 2.3867008908395244e-08 * carbon_per_H;
    abundance[sOII] = 0.23198756365814607 * oxygen_per_H;
    abundance[sOHII] = 0.1331589303319819 * oxygen_per_H;
    abundance[sH2OII] = 4.0012013069760394e-13 * oxygen_per_H;
    abundance[sH3OII] = 2.4440460183318135e-16 * oxygen_per_H;
    abundance[sO2II] = 5.152679418828585e-15 * oxygen_per_H;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z0P1_T30811: {
    /* Root found for the saved z=20, Z=0.1, T=30811 K failure. */
    abundance[sELEC] = 1.0000288624085911;
    abundance[sHI] = 1.3988119506476293e-5;
    abundance[sHII] = 0.99997788016567746;
    abundance[sH2I] = 1.1813936041141837e-14;
    abundance[sHM] = 2.9075900000133324e-14;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 1.4007769001382392e-05 * deuterium_per_H;
    abundance[sDII] = 0.9999859922309734 * deuterium_per_H;
    abundance[sHDI] = 2.5193926802378331e-14 * deuterium_per_H;
#endif
    abundance[sCI] = 0.41074436416763216 * carbon_per_H;
    abundance[sCII] = 2.4536637358330512e-10 * carbon_per_H;
    abundance[sCO] = 0.035396411053947821 * carbon_per_H;
    abundance[sCO2] = 0.55385913887626659 * carbon_per_H;
    abundance[sOI] = 3.1539624857915904e-06 * oxygen_per_H;
    abundance[sOH] = 2.2813151864032878e-14 * oxygen_per_H;
    abundance[sH2O] = 4.4502764742321173e-15 * oxygen_per_H;
    abundance[sO2] = 1.8140318969403823e-14 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 1.5825729643777412e-15 * carbon_per_H;
    abundance[sCH] = 8.5656351341558332e-08 * carbon_per_H;
    abundance[sCH2] = 4.3407772148270566e-13 * carbon_per_H;
    abundance[sOII] = 0.23035969433531353 * oxygen_per_H;
    abundance[sOHII] = 0.14142107924499872 * oxygen_per_H;
    abundance[sH2OII] = 9.1481549955592906e-16 * oxygen_per_H;
    abundance[sH3OII] = 7.7043685156750305e-21 * oxygen_per_H;
    abundance[sO2II] = 4.7612763833223459e-15 * oxygen_per_H;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z0P1_T1261: {
    /* Root found for the saved z=0, Z=0.1, T=1261 K failure. */
    abundance[sELEC] = 0.46299502150158972;
    abundance[sHI] = 0.23374610242570271;
    abundance[sHII] = 0.46296887826087041;
    abundance[sH2I] = 0.15163314890128671;
    abundance[sHM] = 5.9271967626337258e-7;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.56854246447922541 * deuterium_per_H;
    abundance[sDII] = 0.43145739225159541 * deuterium_per_H;
    abundance[sHDI] = 1.4326917919291964e-07 * deuterium_per_H;
#endif
    abundance[sCI] = 0.3130895153223151 * carbon_per_H;
    abundance[sCII] = 0.15716618152268569 * carbon_per_H;
    abundance[sCO] = 0.27452481373998167 * carbon_per_H;
    abundance[sCO2] = 0.2552170854823359 * carbon_per_H;
    abundance[sOI] = 0.062471924402690553 * oxygen_per_H;
    abundance[sOH] = 0.07979391919401424 * oxygen_per_H;
    abundance[sH2O] = 0.054299839781711511 * oxygen_per_H;
    abundance[sO2] = 0.10779712929194582 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 0.0;
    abundance[sCH] = 2.0945925044437425e-06 * carbon_per_H;
    abundance[sCH2] = 3.0934017712505711e-07 * carbon_per_H;
    abundance[sOII] = 0.029653279068297636 * oxygen_per_H;
    abundance[sOHII] = 0.12671312432191931 * oxygen_per_H;
    abundance[sH2OII] = 8.7461868162276262e-05 * oxygen_per_H;
    abundance[sH3OII] = 3.7706842335139667e-08 * oxygen_per_H;
    abundance[sO2II] = 0.0;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z1_T92675: {
    /* Root found for the saved z=20, Z=1, T=92675 K failure. */
    abundance[sELEC] = 1.0000969021535941;
    abundance[sHI] = 1.9564190488324027e-6;
    abundance[sHII] = 0.99991421835454997;
    abundance[sH2I] = 4.4505255218988363e-16;
    abundance[sHM] = 3.4963947708440967e-17;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 1.9574911384217332e-06 * deuterium_per_H;
    abundance[sDII] = 0.99999804250886071 * deuterium_per_H;
    abundance[sHDI] = 9.409536625192744e-16 * deuterium_per_H;
#endif
    abundance[sCI] = 0.17622398547478577 * carbon_per_H;
    abundance[sCII] = 4.3266857145296989e-10 * carbon_per_H;
    abundance[sCO] = 0.3123580503387825 * carbon_per_H;
    abundance[sCO2] = 0.51141792789978646 * carbon_per_H;
    abundance[sOI] = 2.2949359118134894e-07 * oxygen_per_H;
    abundance[sOH] = 4.2331023951825337e-14 * oxygen_per_H;
    abundance[sH2O] = 1.7911128619706699e-15 * oxygen_per_H;
    abundance[sO2] = 1.507438330077436e-14 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 5.4718351623033141e-21 * carbon_per_H;
    abundance[sCH] = 3.5853976269351385e-08 * carbon_per_H;
    abundance[sCH2] = 3.9109948408868464e-16 * carbon_per_H;
    abundance[sOII] = 0.12044065848886583 * oxygen_per_H;
    abundance[sOHII] = 0.14578298273098098 * oxygen_per_H;
    abundance[sH2OII] = 6.06504862821484e-16 * oxygen_per_H;
    abundance[sH3OII] = 5.0329739972684287e-23 * oxygen_per_H;
    abundance[sO2II] = 8.5515414030448649e-15 * oxygen_per_H;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z1_T1501: {
    /* Root found for the saved z=0, Z=1, T=1501 K failure. */
    abundance[sELEC] = 9.5276870514691089e-9;
    abundance[sHI] = 0.011505425276457534;
    abundance[sHII] = 6.8250328029227238e-10;
    abundance[sH2I] = 0.4942257502637345;
    abundance[sHM] = 5.2955689998561437e-15;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.0096957403267301911 * deuterium_per_H;
    abundance[sDII] = 4.8057037427208979e-10 * deuterium_per_H;
    abundance[sHDI] = 0.99030425919269938 * deuterium_per_H;
#endif
    abundance[sCI] = 0.00012273309152635288 * carbon_per_H;
    abundance[sCII] = 4.3554518164961535e-06 * carbon_per_H;
    abundance[sCO] = 0.20079509286493855 * carbon_per_H;
    abundance[sCO2] = 0.79871013079361897 * carbon_per_H;
    abundance[sOI] = 7.3676626582552321e-08 * oxygen_per_H;
    abundance[sOH] = 5.6133378614244161e-06 * oxygen_per_H;
    abundance[sH2O] = 0.011744710820127098 * oxygen_per_H;
    abundance[sO2] = 3.3539650473177086e-10 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 1.2544374952517636e-12 * carbon_per_H;
    abundance[sCH] = 2.8907946132400497e-05 * carbon_per_H;
    abundance[sCH2] = 0.00033877985071273354 * carbon_per_H;
    abundance[sOII] = 6.2281130518873256e-15 * oxygen_per_H;
    abundance[sOHII] = 4.8089696948798804e-14 * oxygen_per_H;
    abundance[sH2OII] = 1.3489000339790489e-10 * oxygen_per_H;
    abundance[sH3OII] = 1.2989171545486086e-05 * oxygen_per_H;
    abundance[sO2II] = 7.6048558837618117e-13 * oxygen_per_H;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z1_T1515: {
    /* Root found for the saved z=20, Z=1, T=1515 K failure. */
    abundance[sELEC] = 0.30236727032410249;
    abundance[sHI] = 0.5795951115982052;
    abundance[sHII] = 0.30233947754074625;
    abundance[sH2I] = 0.059027888873290288;
    abundance[sHM] = 9.7375063629401053e-8;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.65268027432023734 * deuterium_per_H;
    abundance[sDII] = 0.34731963014074579 * deuterium_per_H;
    abundance[sHDI] = 9.5539016841133811e-08 * deuterium_per_H;
#endif
    abundance[sCI] = 0.055778897765330474 * carbon_per_H;
    abundance[sCII] = 0.037103886184385503 * carbon_per_H;
    abundance[sCO] = 0.050114573747566719 * carbon_per_H;
    abundance[sCO2] = 0.85699860392694993 * carbon_per_H;
    abundance[sOI] = 0.0082636447298697624 * oxygen_per_H;
    abundance[sOH] = 0.0039985828062348051 * oxygen_per_H;
    abundance[sH2O] = 0.0023895405694149374 * oxygen_per_H;
    abundance[sO2] = 0.0028113643633383405 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 0.0;
    abundance[sCH] = 3.9031875811306666e-06 * carbon_per_H;
    abundance[sCH2] = 1.3518818628457855e-07 * carbon_per_H;
    abundance[sOII] = 0.0024330771918273058 * oxygen_per_H;
    abundance[sOHII] = 0.0077919718795464452 * oxygen_per_H;
    abundance[sH2OII] = 5.9777871720955049e-06 * oxygen_per_H;
    abundance[sH3OII] = 1.5508869543216389e-09 * oxygen_per_H;
    abundance[sO2II] = 0.0;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z1_T1308: {
    /* Molecular root found for the saved z=20, Z=1, T=1308 K failure. */
    abundance[sELEC] = 3.3816627299155693e-8;
    abundance[sHI] = 0.090029236423097111;
    abundance[sHII] = 5.0973636985557156e-9;
    abundance[sH2I] = 0.45495950168833826;
    abundance[sHM] = 1.5124297197929668e-14;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.078604377329827932 * deuterium_per_H;
    abundance[sDII] = 3.6253220382214248e-09 * deuterium_per_H;
    abundance[sHDI] = 0.92139561904485001 * deuterium_per_H;
#endif
    abundance[sCI] = 0.00010729239601975147 * carbon_per_H;
    abundance[sCII] = 7.0583298231340727e-06 * carbon_per_H;
    abundance[sCO] = 0.2188772598784639 * carbon_per_H;
    abundance[sCO2] = 0.78100635567674803 * carbon_per_H;
    abundance[sOI] = 4.8303052066157707e-06 * oxygen_per_H;
    abundance[sOH] = 3.9155292434097371e-05 * oxygen_per_H;
    abundance[sH2O] = 0.021194761703265941 * oxygen_per_H;
    abundance[sO2] = 5.6703842283513253e-10 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 1.8122001412441948e-12 * carbon_per_H;
    abundance[sCH] = 9.4165101577627573e-07 * carbon_per_H;
    abundance[sCH2] = 1.0920661172071571e-06 * carbon_per_H;
    abundance[sOII] = 9.1001567010018589e-14 * oxygen_per_H;
    abundance[sOHII] = 1.4011254630198914e-12 * oxygen_per_H;
    abundance[sH2OII] = 1.9757893779088965e-09 * oxygen_per_H;
    abundance[sH3OII] = 4.6065391738823482e-05 * oxygen_per_H;
    abundance[sO2II] = 2.457095231293349e-12 * oxygen_per_H;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z0P1_T1625: {
    /* Molecular root found for the saved z=15, Z=0.1, T=1625 K
     * energy-trial failure; C/O entries are fractions of the cell budgets. */
    abundance[sELEC] = 4.5382337802913465e-6;
    abundance[sHI] = 0.13212707000017435;
    abundance[sHII] = 4.5367772036671654e-6;
    abundance[sH2I] = 0.43392009380269708;
    abundance[sHM] = 6.6903775210040103e-11;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.10946514174239527 * deuterium_per_H;
    abundance[sDII] = 3.2486178581308471e-11 * deuterium_per_H;
    abundance[sHDI] = 0.89053485822511846 * deuterium_per_H;
#endif
    abundance[sCI] = 9.3096492767352196e-05 * carbon_per_H;
    abundance[sCII] = 4.4569546036354014e-06 * carbon_per_H;
    abundance[sCO] = 0.23005065177422099 * carbon_per_H;
    abundance[sCO2] = 0.7695744408677172 * carbon_per_H;
    abundance[sOI] = 1.9796532563442733e-06 * oxygen_per_H;
    abundance[sOH] = 0.00011036862357231639 * oxygen_per_H;
    abundance[sH2O] = 0.015771330203187592 * oxygen_per_H;
    abundance[sO2] = 0.0059008746851208398 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 9.6774790589322504e-13 * carbon_per_H;
    abundance[sCH] = 2.1827241846740645e-05 * carbon_per_H;
    abundance[sCH2] = 0.00025552666787627637 * carbon_per_H;
    abundance[sOII] = 1.67504324635051e-11 * oxygen_per_H;
    abundance[sOHII] = 4.8927414716404434e-09 * oxygen_per_H;
    abundance[sH2OII] = 7.0499190119400096e-08 * oxygen_per_H;
    abundance[sH3OII] = 2.3970497555877307e-05 * oxygen_per_H;
    abundance[sO2II] = 5.7208057661281534e-13 * oxygen_per_H;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z0P1_T13492: {
    /* High-ionization grid root found for the saved z=0, Z=0.1,
     * T=13492 K energy trial; C/O entries are fractions of the cell budgets. */
    abundance[sELEC] = 0.94198017890404606;
    abundance[sHI] = 0.05805441285023856;
    abundance[sHII] = 0.94192033322456736;
    abundance[sH2I] = 4.3520211046943833e-10;
    abundance[sHM] = 1.3618147972046997e-8;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.05823040491849979 * deuterium_per_H;
    abundance[sDII] = 0.94176959271852978 * deuterium_per_H;
    abundance[sHDI] = 2.3629704279908451e-09 * deuterium_per_H;
#endif
    abundance[sCI] = 0.46054678135670052 * carbon_per_H;
    abundance[sCII] = 1.6402595138209912e-10 * carbon_per_H;
    abundance[sCO] = 0.28423583171314676 * carbon_per_H;
    abundance[sCO2] = 0.25521728747702749 * carbon_per_H;
    abundance[sOI] = 0.007138333075803199 * oxygen_per_H;
    abundance[sOH] = 3.8829668141452356e-11 * oxygen_per_H;
    abundance[sH2O] = 4.3670123732483805e-13 * oxygen_per_H;
    abundance[sO2] = 7.8465053308857358e-18 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 1.1106895007463042e-15 * carbon_per_H;
    abundance[sCH] = 9.928308830329291e-08 * carbon_per_H;
    abundance[sCH2] = 6.0099469746713077e-12 * carbon_per_H;
    abundance[sOII] = 0.11719178369964381 * oxygen_per_H;
    abundance[sOHII] = 0.43894666837814433 * oxygen_per_H;
    abundance[sH2OII] = 2.2121927277104815e-12 * oxygen_per_H;
    abundance[sH3OII] = 9.6192237307053628e-17 * oxygen_per_H;
    abundance[sO2II] = 5.2162489219046557e-12 * oxygen_per_H;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z0P1_T2817: {
    /* Partly ionized root found for the saved z=0, Z=0.1,
     * T=2817 K energy trial; C/O entries are fractions of the cell budgets. */
    abundance[sELEC] = 0.12300980603699925;
    abundance[sHI] = 0.85730009464603152;
    abundance[sHII] = 0.12300585195318735;
    abundance[sH2I] = 0.0098465571490409364;
    abundance[sHM] = 3.0749809613547881e-8;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.85836434855271337 * deuterium_per_H;
    abundance[sDII] = 0.12121731753160057 * deuterium_per_H;
    abundance[sHDI] = 0.020418333915686041 * deuterium_per_H;
#endif
    abundance[sCI] = 4.312599135035379e-08 * carbon_per_H;
    abundance[sCII] = 0.0013121343296731871 * carbon_per_H;
    abundance[sCO] = 0.20658443084930209 * carbon_per_H;
    abundance[sCO2] = 0.79210339168714639 * carbon_per_H;
    abundance[sOI] = 0.0093382915271441706 * oxygen_per_H;
    abundance[sOH] = 0.00013415185487998418 * oxygen_per_H;
    abundance[sH2O] = 0.00018342356776905814 * oxygen_per_H;
    abundance[sO2] = 9.4407745277954418e-06 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 7.8869720342315899e-12 * carbon_per_H;
    abundance[sCH] = 0.0;
    abundance[sCH2] = 0.0;
    abundance[sOII] = 0.0013892966545835995 * oxygen_per_H;
    abundance[sOHII] = 0.004775214663691291 * oxygen_per_H;
    abundance[sH2OII] = 4.1759429977669597e-06 * oxygen_per_H;
    abundance[sH3OII] = 1.2883162966067244e-09 * oxygen_per_H;
    abundance[sO2II] = 0.0;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z1_T3137: {
    /* Partly ionized root found for the saved z=0, Z=1,
     * T=3137 K energy trial. */
    abundance[sELEC] = 0.24368227658044167;
    abundance[sHI] = 0.74734107188133525;
    abundance[sHII] = 0.24364822196622987;
    abundance[sH2I] = 0.0044765617199466444;
    abundance[sHM] = 2.3168149884005082e-8;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.47417178651901043 * deuterium_per_H;
    abundance[sDII] = 0.1969506148859779 * deuterium_per_H;
    abundance[sHDI] = 0.32887759859501159 * deuterium_per_H;
#endif
    abundance[sCI] = 0.17442212706099508 * carbon_per_H;
    abundance[sCII] = 0.060721166576923551 * carbon_per_H;
    abundance[sCO] = 0.25251267363089019 * carbon_per_H;
    abundance[sCO2] = 0.51227272803344326 * carbon_per_H;
    abundance[sOI] = 0.14082206413494913 * oxygen_per_H;
    abundance[sOH] = 0.083130614799223984 * oxygen_per_H;
    abundance[sH2O] = 2.8316883187797803e-07 * oxygen_per_H;
    abundance[sO2] = 0.029232659883238053 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 0.0;
    abundance[sCH] = 7.1067038431208955e-05 * carbon_per_H;
    abundance[sCH2] = 2.3765931666264659e-07 * carbon_per_H;
    abundance[sOII] = 0.015754989461827611 * oxygen_per_H;
    abundance[sOHII] = 0.0;
    abundance[sH2OII] = 0.0;
    abundance[sH3OII] = 0.0;
    abundance[sO2II] = 0.0;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_Z0P1_T2055: {
    /* Molecular root found for the saved z=0, Z=0.1,
     * T=2055 K energy trial; C/O entries are fractions of the cell budgets. */
    abundance[sELEC] = 1.7292161219077955e-4;
    abundance[sHI] = 0.15260158073989594;
    abundance[sHII] = 1.7291719422397354e-4;
    abundance[sH2I] = 0.42359976420960388;
    abundance[sHM] = 7.1611168879531515e-10;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.12623884896278828 * deuterium_per_H;
    abundance[sDII] = 0.00013723739971462404 * deuterium_per_H;
    abundance[sHDI] = 0.87362391363749703 * deuterium_per_H;
#endif
    abundance[sCI] = 5.2160551176691042e-05 * carbon_per_H;
    abundance[sCII] = 1.4881568540110692e-07 * carbon_per_H;
    abundance[sCO] = 0.18216435899260691 * carbon_per_H;
    abundance[sCO2] = 0.81777009075378826 * carbon_per_H;
    abundance[sOI] = 3.6027398847160756e-05 * oxygen_per_H;
    abundance[sOH] = 0.00016232822730612457 * oxygen_per_H;
    abundance[sH2O] = 0.00083590687076442679 * oxygen_per_H;
    abundance[sO2] = 8.6090684693585697e-16 * oxygen_per_H;
#ifndef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = 9.4152567065077251e-15 * carbon_per_H;
    abundance[sCH] = 6.4963970771598695e-06 * carbon_per_H;
    abundance[sCH2] = 6.7444896562348756e-06 * carbon_per_H;
    abundance[sOII] = 3.7553177684794489e-09 * oxygen_per_H;
    abundance[sOHII] = 1.4388884178582685e-07 * oxygen_per_H;
    abundance[sH2OII] = 3.6885107266347052e-06 * oxygen_per_H;
    abundance[sH3OII] = 1.4710393796314679e-05 * oxygen_per_H;
    abundance[sO2II] = 6.242783514561929e-13 * oxygen_per_H;
#endif
    break;
  }
#else
  case CHEM_NEWTON_RESET_INITIAL_H2: {
    abundance[sHI] = 0.99999;
    abundance[sELEC] = 1.e-5;
    abundance[sHII] = 1.e-5;
    abundance[sH2I] = 1.e-10;
    abundance[sHM] = 1.e-15;
    break;
  }

  case CHEM_NEWTON_RESET_FULLY_IONIZED_H: {
    abundance[sHII] = 0.99999;
    abundance[sELEC] = 0.99999;
    abundance[sHI] = 1.e-5;
    abundance[sH2I] = 1.e-10;
    abundance[sHM] = 1.e-15;
    break;
  }

  case CHEM_NEWTON_RESET_MOLECULAR_H: {
    abundance[sHII] = 1.e-10;
    abundance[sELEC] = 1.e-10;
    abundance[sHI] = 1.e-5;
    abundance[sH2I] = 0.499995;
    abundance[sHM] = 1.e-15;
    break;
  }
#endif

#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  case CHEM_NEWTON_RESET_CO_RICH:
  case CHEM_NEWTON_RESET_CO2_RICH:
  {
    abundance[sCI] = abundance[sCII] = abundance[sCO] = abundance[sCO2] = 0.0;
    abundance[sOI] = abundance[sOH] = abundance[sH2O] = abundance[sO2] = 0.0;
    if(reset == CHEM_NEWTON_RESET_CO_RICH) {
      abundance[sCO] = dmin(carbon_per_H, oxygen_per_H);
      abundance[sCII] = carbon_per_H - abundance[sCO];
      abundance[sO2] = 0.5 * (oxygen_per_H - abundance[sCO]);
    } else if(reset == CHEM_NEWTON_RESET_CO2_RICH) {
      abundance[sCO2] = dmin(carbon_per_H, 0.5 * oxygen_per_H);
      abundance[sCII] = carbon_per_H - abundance[sCO2];
      abundance[sO2] = 0.5 * (oxygen_per_H - 2.0 * abundance[sCO2]);
    }
    break;
  }
#endif

#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  default:
    chemistry_newton_apply_carbon_oxygen_corner_reset(reset, composition,
                                                      abundance);
    break;
#else
  default:
    break;
#endif
  }
#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  // A reduced network may omit part of a saved partition. Normalize the
  // carbon carriers that are present before accounting for oxygen in CO.
  double carbon = 0.;
  for(int j = 0; j < N_SP; ++j)
    carbon += chemistry_species_definition(static_cast<SPECIES>(j))->nuclei[CHEM_ELEMENT_C] * abundance[j];
  if(carbon > 0.) {
    for(int j = 0; j < N_SP; ++j)
      if(chemistry_species_definition(static_cast<SPECIES>(j))->nuclei[CHEM_ELEMENT_C])
        abundance[j] *= carbon_per_H / carbon;
  } else {
    abundance[sCI] = carbon_per_H;
  }

  // A saved partition can bind more oxygen in CO and CO2 than this cell
  // contains. Release excess carbon into CI, then scale oxygen-only species.
  double bound = 0., oxygen_only = 0.;
  for(int j = 0; j < N_SP; ++j) {
    const auto *n = chemistry_species_definition(static_cast<SPECIES>(j))->nuclei;
    if(!n[CHEM_ELEMENT_O]) continue;
    if(n[CHEM_ELEMENT_C]) bound += n[CHEM_ELEMENT_O] * abundance[j];
    else oxygen_only += n[CHEM_ELEMENT_O] * dmax(0., abundance[j]);
  }
  const double available = dmax(0., oxygen_per_H - bound);
  for(int j = 0; j < N_SP; ++j) {
    const auto *n = chemistry_species_definition(static_cast<SPECIES>(j))->nuclei;
    if(!n[CHEM_ELEMENT_O]) continue;
    if(n[CHEM_ELEMENT_C]) {
      if(bound > oxygen_per_H) {
        const double kept = abundance[j] * (oxygen_per_H / bound);
        abundance[sCI] += abundance[j] - kept;
        abundance[j] = kept;
      }
    } else {
      abundance[j] = oxygen_only > 0. ? dmax(0., abundance[j]) * (available / oxygen_only) : 0.;
    }
  }
  if(oxygen_only == 0.) abundance[sOI] = available;
#endif
}

#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
static void chemistry_newton_apply_carbon_oxygen_corner_reset(
    ChemNewtonResetIndex reset, const ChemistryComposition &composition, double *abundance) {
  const double carbon_per_H = composition.C_number_fraction / composition.H_number_fraction;
  const double oxygen_per_H = composition.O_number_fraction / composition.H_number_fraction;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
  const double deuterium_per_H = composition.D_number_fraction / composition.H_number_fraction;
#endif
  if(reset < CHEM_NEWTON_RESET_MOLECULAR_RESERVOIR_CORNER ||
      reset > CHEM_NEWTON_RESET_LAST)
    return;

  switch(reset){
  case CHEM_NEWTON_RESET_MOLECULAR_RESERVOIR_CORNER: {
    /* Network-independent molecular reservoir corner.  This is generated
     * from the current element totals, not copied from a saved sample. */
    const double reset_trace_fraction = 1.e-10;
    abundance[sELEC] = 1.e-12;
    abundance[sHI] = 1.25e-7;
    abundance[sHII] = 1.e-13;
    abundance[sH2I] = 0.0;
    abundance[sHM] = 1.e-30;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 7.2e-5 * deuterium_per_H;
    abundance[sDII] = 1.e-12 * deuterium_per_H;
    abundance[sHDI] = deuterium_per_H - abundance[sDI] - abundance[sDII];
#endif
    abundance[sCI] = abundance[sCII] =
        reset_trace_fraction * carbon_per_H;
    abundance[sCO2] = 0.01582 * carbon_per_H;
    abundance[sCO] =
        carbon_per_H - abundance[sCI] - abundance[sCII] - abundance[sCO2];
    abundance[sOH] = abundance[sH2O] =
        reset_trace_fraction * oxygen_per_H;
    abundance[sO2] = 5.e-4 * oxygen_per_H;
    abundance[sOI] = oxygen_per_H - abundance[sCO] -
                     2.0 * abundance[sCO2] - abundance[sOH] - abundance[sH2O] -
                     2.0 * abundance[sO2];
    /* Complete the H budget only after every H-bearing D/O species has
     * been assigned.  The previous formula omitted HD/OH/H2O and made HI
     * negative when an inherited HI chart reconstructed the reset. */
    double reset_fixed_hydrogen = abundance[sHI] + abundance[sHII] +
                                  abundance[sHM] + abundance[sOH] +
                                  2.0 * abundance[sH2O];
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    reset_fixed_hydrogen += abundance[sHDI];
#endif
    abundance[sH2I] = 0.5 * (1.0 - reset_fixed_hydrogen);
#ifdef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = abundance[sCH] = abundance[sCH2] = 0.0;
    abundance[sOII] = abundance[sOHII] = abundance[sH2OII] = 0.0;
    abundance[sH3OII] = abundance[sO2II] = 0.0;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_CI_H2O_CORNER:
  case CHEM_NEWTON_RESET_CO_OI_CORNER:
  {
    /* Two conservation-valid boundary charts selected by direct Newton
     * replay.  Both are element-total normalized and therefore work at
     * arbitrary metallicity: CI/H2O and CO/OI reservoirs. */
    const double reset_epsilon_co = 1.e-4;
    const double reset_epsilon_h = 1.e-6;
    const double reset_epsilon_d = 1.e-8;
    double reset_carbon_scale =
        carbon_per_H / (1.0 + 3.0 * reset_epsilon_co);
    abundance[sCI] = abundance[sCII] = abundance[sCO] = abundance[sCO2] =
        reset_epsilon_co * reset_carbon_scale;
    if(reset == CHEM_NEWTON_RESET_CI_H2O_CORNER)
      abundance[sCI] = reset_carbon_scale;
    else
      abundance[sCO] = reset_carbon_scale;
    double reset_oxygen_free =
        oxygen_per_H - abundance[sCO] - 2.0 * abundance[sCO2];
    double reset_oxygen_scale =
        reset_oxygen_free / (1.0 + 4.0 * reset_epsilon_co);
    abundance[sOI] = abundance[sOH] = abundance[sH2O] = abundance[sO2] =
        reset_epsilon_co * reset_oxygen_scale;
    if(reset == CHEM_NEWTON_RESET_CI_H2O_CORNER)
      abundance[sH2O] = reset_oxygen_scale;
    else
      abundance[sOI] = reset_oxygen_scale;
    abundance[sHM] = 1.e-30;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    double reset_deuterium_scale =
        deuterium_per_H / (1.0 + 2.0 * reset_epsilon_d);
    abundance[sDI] = reset_deuterium_scale;
    abundance[sDII] = abundance[sHDI] = reset_epsilon_d * reset_deuterium_scale;
#endif
    double reset_fixed_hydrogen =
        abundance[sHM] + abundance[sOH] + 2.0 * abundance[sH2O];
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    reset_fixed_hydrogen += abundance[sHDI];
#endif
    double reset_hydrogen_scale =
        (1.0 - reset_fixed_hydrogen) / (2.0 + 2.0 * reset_epsilon_h);
    abundance[sHI] = abundance[sHII] = reset_epsilon_h * reset_hydrogen_scale;
    abundance[sH2I] = reset_hydrogen_scale;
    abundance[sELEC] = dmax(abundance[sHII] + abundance[sCII]
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
                                + abundance[sDII]
#endif
                                - abundance[sHM],
                            1.e-80);
#ifdef CHEMISTRY_INTERMEDIATE_EQUILIBRIUM
    abundance[sCOII] = abundance[sCH] = abundance[sCH2] = 0.0;
    abundance[sOII] = abundance[sOHII] = abundance[sH2OII] = 0.0;
    abundance[sH3OII] = abundance[sO2II] = 0.0;
#endif
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_SAMPLE_88: {
    /* Near-root state found by direct C/O-chart replay for off-trajectory
     * sample 88 at Z=0.01, nH=7.872536470626472e15 cm^-3,
     * T=1361.4753088816972 K and dt=2.1183195127816079e9 s.  Store the
     * C and free-O distributions as element-total fractions so this is a
     * physical reset state rather than a Z-specific abundance vector. */
    abundance[sHI] = 9.740873540219346e-5;
    abundance[sHII] = 1.097372861653367e-16;
    abundance[sH2I] = 0.49993281348707092;
    abundance[sHM] = 1.3578795895763941e-18;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 8.3357075205194741e-05 * deuterium_per_H;
    abundance[sDII] = 1.3095330796247526e-16 * deuterium_per_H;
    abundance[sHDI] = 0.99991664292479465 * deuterium_per_H;
#endif
    abundance[sCI] = 2.7236981931876617e-5 * carbon_per_H;
    abundance[sCII] = 9.2726272782868038e-15 * carbon_per_H;
    abundance[sCO] = 0.057427191664080272 * carbon_per_H;
    abundance[sCO2] = 0.51325729125156616 * carbon_per_H;
    abundance[sCOII] = 5.2377565302451654e-22 * carbon_per_H;
    abundance[sCH] = 0.00034537570760752605 * carbon_per_H;
    abundance[sCH2] = 0.42894290439480498 * carbon_per_H;

    double reset_free_oxygen = oxygen_per_H - abundance[sCO] -
                               2.0 * abundance[sCO2] - abundance[sCOII];
    abundance[sOI] = 2.7154698158130587e-10 * reset_free_oxygen;
    abundance[sOH] = 2.3053443829496498e-6 * reset_free_oxygen;
    abundance[sH2O] = 0.99999686142535715 * reset_free_oxygen;
    abundance[sO2] = 4.510173344787477e-16 * reset_free_oxygen;
    abundance[sOII] = 2.168339254323813e-25 * reset_free_oxygen;
    abundance[sOHII] = 1.0656894832838836e-21 * reset_free_oxygen;
    abundance[sH2OII] = 1.8247884206553372e-15 * reset_free_oxygen;
    abundance[sH3OII] = 8.3295871001195412e-7 * reset_free_oxygen;
    abundance[sO2II] = 9.2579730581472613e-22 * reset_free_oxygen;
    abundance[sELEC] =
        dmax(abundance[sHII] + abundance[sCII] + abundance[sCOII] +
                 abundance[sOII] + abundance[sOHII] + abundance[sH2OII] +
                 abundance[sH3OII] + abundance[sO2II]
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
                 + abundance[sDII]
#endif
                 - abundance[sHM],
             1.e-80);
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_SAMPLE_3624: {
    /* Root reached from off-trajectory sample 3624 at Z=0.01,
     * nH=5.1162223511819658e12 cm^-3, T=561.97213743466682 K and
     * dt=2.6882432374101944e10 s.  C/O abundances are stored per unit
     * metallicity; the conservation reconstruction below absorbs their
     * metallicity-dependent H and charge budgets. */
    abundance[sELEC] = 1.7377056872432293e-11;
    abundance[sHI] = 2.4943441957980505e-5;
    abundance[sHII] = 5.5963065945879032e-15;
    abundance[sH2I] = 0.49996462101189643;
    abundance[sHM] = 2.9032775962086918e-18;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 2.777545209285326e-05 * deuterium_per_H;
    abundance[sDII] = 2.3344397623214695e-15 * deuterium_per_H;
    abundance[sHDI] = 0.99997222454790491 * deuterium_per_H;
#endif
    abundance[sCI] = 0.22997442270789065 * carbon_per_H;
    abundance[sCII] = 6.4265814842967602e-11 * carbon_per_H;
    abundance[sCO] = 0.01213421425699383 * carbon_per_H;
    abundance[sCO2] = 4.0405344933382218e-07 * carbon_per_H;
    abundance[sOI] = 1.3276892962151902e-12 * oxygen_per_H;
    abundance[sOH] = 4.2046934509477233e-10 * oxygen_per_H;
    abundance[sH2O] = 0.99332799228389657 * oxygen_per_H;
    abundance[sO2] = 1.0471020486601593e-12 * oxygen_per_H;
    abundance[sCOII] = 6.7838720513438879e-21 * carbon_per_H;
    abundance[sCH] = 0.00098148814368154667 * carbon_per_H;
    abundance[sCH2] = 0.75690947077371884 * carbon_per_H;
    abundance[sOII] = 1.2758993376727535e-26 * oxygen_per_H;
    abundance[sOHII] = 9.8216324807254172e-24 * oxygen_per_H;
    abundance[sH2OII] = 9.2432754185353144e-14 * oxygen_per_H;
    abundance[sH3OII] = 3.0210886588695487e-06 * oxygen_per_H;
    abundance[sO2II] = 7.0316740122402783e-18 * oxygen_per_H;
    break;
  }
  case CHEM_NEWTON_RESET_SAVED_SAMPLE_16123: {
    /* Root reached from off-trajectory sample 16123 at Z=0.01,
     * nH=1.7367829880121902e6 cm^-3, T=7.3848425884177065 K and
     * dt=4.3867186761266769e14 s. */
    abundance[sELEC] = 6.7702006277014125e-9;
    abundance[sHI] = 0.0060127875042547572;
    abundance[sHII] = 2.8307320932470535e-14;
    abundance[sH2I] = 0.49699165106017362;
    abundance[sHM] = 1.9316995099120814e-17;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.99989762180862363 * deuterium_per_H;
    abundance[sDII] = 7.0663358222890931e-17 * deuterium_per_H;
    abundance[sHDI] = 0.00010237819137622452 * deuterium_per_H;
#endif
    abundance[sCI] = 0.24158855304375546 * carbon_per_H;
    abundance[sCII] = 0.0021424567762563691 * carbon_per_H;
    abundance[sCO] = 0.31135156527563268 * carbon_per_H;
    abundance[sCO2] = 0.44491262700895462 * carbon_per_H;
    abundance[sOI] = 0.00010130547169399198 * oxygen_per_H;
    abundance[sOH] = 1.2266603110703295e-05 * oxygen_per_H;
    abundance[sH2O] = 0.33976142423784617 * oxygen_per_H;
    abundance[sO2] = 1.1572122089913266e-09 * oxygen_per_H;
    abundance[sCOII] = 2.5802398805143001e-11 * carbon_per_H;
    abundance[sCH] = 4.0582884624523931e-06 * carbon_per_H;
    abundance[sCH2] = 7.3958113605205425e-07 * carbon_per_H;
    abundance[sOII] = 5.7214907597409502e-18 * oxygen_per_H;
    abundance[sOHII] = 1.2311450582812846e-17 * oxygen_per_H;
    abundance[sH2OII] = 1.6089624639205348e-13 * oxygen_per_H;
    abundance[sH3OII] = 1.5381329386982539e-09 * oxygen_per_H;
    abundance[sO2II] = 3.7115895463283173e-18 * oxygen_per_H;
    break;
  }
  case CHEM_NEWTON_RESET_GRID_SAMPLE_24548: {
    /* Direct-Newton grid candidate 81312 for off-trajectory sample 24548
     * at Z=0.01.  It converges under the ordinary maximum-reservoir chart
     * in ten iterations; C/O entries are fractions of the cell budgets. */
    abundance[sELEC] = 2.7906630211449072e-6;
    abundance[sHI] = 0.018204671462273718;
    abundance[sHII] = 2.1112122281401323e-10;
    abundance[sH2I] = 0.49089189183000276;
    abundance[sHM] = 4.7800845857078197e-19;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.90487802410036233 * deuterium_per_H;
    abundance[sDII] = 0.093450287644844129 * deuterium_per_H;
    abundance[sHDI] = 0.0016716882547934831 * deuterium_per_H;
#endif
    abundance[sCI] = 0.99192314792649927 * carbon_per_H;
    abundance[sCII] = 0.0075416272202535285 * carbon_per_H;
    abundance[sCO] = 0.00030740721778302831 * carbon_per_H;
    abundance[sCO2] = 0.00022781763546428282 * carbon_per_H;
    abundance[sOI] = 2.3533700883113468e-08 * oxygen_per_H;
    abundance[sOH] = 6.8272131323183042e-08 * oxygen_per_H;
    abundance[sH2O] = 0.99958047272638573 * oxygen_per_H;
    abundance[sO2] = 4.6928297185392676e-08 * oxygen_per_H;
    abundance[sCOII] = abundance[sCH] = abundance[sCH2] = 0.0;
    abundance[sOII] = abundance[sOHII] = abundance[sH2OII] = 0.0;
    abundance[sH3OII] = abundance[sO2II] = 0.0;
    break;
  }
  case CHEM_NEWTON_RESET_H2_DI_CO_OI_CORNER: {
    /* Conservation-valid H2 + DI + CO + OI corner found by direct Newton
     * replay for off-trajectory sample 16475. */
    const double reset_trace_fraction = 1.e-16;
    abundance[sELEC] = 5.0000000327602629e-13;
    abundance[sHI] = 4.9999999999949997e-13;
    abundance[sHII] = 4.9999999999949997e-13;
    abundance[sH2I] = 0.49999999999949996;
    abundance[sHM] = 1.e-30;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = deuterium_per_H / (1.0 + 2.0 * reset_trace_fraction);
    abundance[sDII] = abundance[sHDI] = reset_trace_fraction * abundance[sDI];
#endif
    abundance[sCO] = carbon_per_H / (1.0 + 3.0 * reset_trace_fraction);
    abundance[sCI] = abundance[sCII] = abundance[sCO2] =
        reset_trace_fraction * abundance[sCO];
    double reset_free_oxygen =
        oxygen_per_H - abundance[sCO] - 2.0 * abundance[sCO2];
    abundance[sOI] = reset_free_oxygen / (1.0 + 4.0 * reset_trace_fraction);
    abundance[sOH] = abundance[sH2O] = abundance[sO2] =
        reset_trace_fraction * abundance[sOI];
    abundance[sCOII] = abundance[sCH] = abundance[sCH2] = 0.0;
    abundance[sOII] = abundance[sOHII] = abundance[sH2OII] = 0.0;
    abundance[sH3OII] = abundance[sO2II] = 0.0;
    break;
  }
  case CHEM_NEWTON_RESET_H2_DI_CI_OI_CORNER: {
    /* Conservation-valid H2 + DI + CI + OI corner found by direct Newton
     * replay for off-trajectory sample 27727. */
    const double reset_trace_fraction = 1.e-16;
    abundance[sELEC] = 4.9999999500032774e-9;
    abundance[sHI] = 4.9999999500000009e-9;
    abundance[sHII] = 4.9999999500000009e-9;
    abundance[sH2I] = 0.49999999500000009;
    abundance[sHM] = 1.e-30;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = deuterium_per_H / (1.0 + 2.0 * reset_trace_fraction);
    abundance[sDII] = abundance[sHDI] = reset_trace_fraction * abundance[sDI];
#endif
    abundance[sCI] = carbon_per_H / (1.0 + 3.0 * reset_trace_fraction);
    abundance[sCII] = abundance[sCO] = abundance[sCO2] =
        reset_trace_fraction * abundance[sCI];
    double reset_free_oxygen =
        oxygen_per_H - abundance[sCO] - 2.0 * abundance[sCO2];
    abundance[sOI] = reset_free_oxygen / (1.0 + 4.0 * reset_trace_fraction);
    abundance[sOH] = abundance[sH2O] = abundance[sO2] =
        reset_trace_fraction * abundance[sOI];
    abundance[sCOII] = abundance[sCH] = abundance[sCH2] = 0.0;
    abundance[sOII] = abundance[sOHII] = abundance[sH2OII] = 0.0;
    abundance[sH3OII] = abundance[sO2II] = 0.0;
    break;
  }
  case CHEM_NEWTON_RESET_H2_CO_OI_BROAD_D_CORNER: {
    /* H2 + CO + OI corner with a broader D trace.  Direct replay reaches
     * off-trajectory sample 95470 in seven Newton iterations. */
    const double reset_co_trace_fraction = 1.e-16;
    const double reset_d_trace_fraction = 1.e-4;
    abundance[sELEC] = 5.0000000327602629e-13;
    abundance[sHI] = 4.9999999999949997e-13;
    abundance[sHII] = 4.9999999999949997e-13;
    abundance[sH2I] = 0.49999999999949996;
    abundance[sHM] = 1.e-30;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] =
        deuterium_per_H / (1.0 + 2.0 * reset_d_trace_fraction);
    abundance[sDII] = abundance[sHDI] = reset_d_trace_fraction * abundance[sDI];
#endif
    abundance[sCO] = carbon_per_H / (1.0 + 3.0 * reset_co_trace_fraction);
    abundance[sCI] = abundance[sCII] = abundance[sCO2] =
        reset_co_trace_fraction * abundance[sCO];
    double reset_free_oxygen =
        oxygen_per_H - abundance[sCO] - 2.0 * abundance[sCO2];
    abundance[sOI] = reset_free_oxygen / (1.0 + 4.0 * reset_co_trace_fraction);
    abundance[sOH] = abundance[sH2O] = abundance[sO2] =
        reset_co_trace_fraction * abundance[sOI];
    abundance[sCOII] = abundance[sCH] = abundance[sCH2] = 0.0;
    abundance[sOII] = abundance[sOHII] = abundance[sH2OII] = 0.0;
    abundance[sH3OII] = abundance[sO2II] = 0.0;
    break;
  }
  case CHEM_NEWTON_RESET_COLD_CH2_H2O_CORNER: {
    /* Cold, dense CH2/H2O reservoir branch reached from off-trajectory
     * sample 1149 at Z=0.01, nH=9.956139068448704e15 cm^-3,
     * T=328.0969143137591 K and dt=1.693861624390862e8 s.  Store C and
     * free-O distributions as element-total fractions so the candidate is
     * conservation-valid at arbitrary metallicity. */
    abundance[sHI] = 2.0146333439264597e-6;
    abundance[sHII] = 4.0474475656545944e-16;
    abundance[sH2I] = 0.49997548763421412;
    abundance[sHM] = 5.8817281868462176e-17;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 3.0882972464142149e-06 * deuterium_per_H;
    abundance[sDII] = 6.0250949540278093e-16 * deuterium_per_H;
    abundance[sHDI] = 0.99999691170275296 * deuterium_per_H;
#endif
    abundance[sCI] = 0.018750348837055668 * carbon_per_H;
    abundance[sCII] = 0.00021187284415783157 * carbon_per_H;
    abundance[sCO] = 0.023110055861679645 * carbon_per_H;
    abundance[sCO2] = 8.8836870627141572e-6 * carbon_per_H;
    abundance[sCOII] = 2.4837219534712631e-13 * carbon_per_H;
    abundance[sCH] = 0.00093439785259926919 * carbon_per_H;
    abundance[sCH2] = 0.95698444091719648 * carbon_per_H;

    double reset_free_oxygen = oxygen_per_H - abundance[sCO] -
                               2.0 * abundance[sCO2] - abundance[sCOII];
    abundance[sOI] = 2.6424397940109715e-10 * reset_free_oxygen;
    abundance[sOH] = 4.0151998418255464e-10 * reset_free_oxygen;
    abundance[sH2O] = 0.99999999051252841 * reset_free_oxygen;
    abundance[sO2] = 1.9537449426693896e-9 * reset_free_oxygen;
    abundance[sOII] = 9.5418100473327514e-19 * reset_free_oxygen;
    abundance[sOHII] = 7.0003522283248861e-16 * reset_free_oxygen;
    abundance[sH2OII] = 7.5817045187696974e-15 * reset_free_oxygen;
    abundance[sH3OII] = 4.9142059577934431e-9 * reset_free_oxygen;
    abundance[sO2II] = 1.7666211423415686e-15 * reset_free_oxygen;
    abundance[sELEC] =
        dmax(abundance[sHII] + abundance[sCII] + abundance[sCOII] +
                 abundance[sOII] + abundance[sOHII] + abundance[sH2OII] +
                 abundance[sH3OII] + abundance[sO2II]
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
                 + abundance[sDII]
#endif
                 - abundance[sHM],
             1.e-80);
    break;
  }
  case CHEM_NEWTON_RESET_COLD_CO_O_O2_CORNER: {
    /* Cold molecular CO/O/O2 basin reached by off-trajectory sample 20 at
     * Z=0.01, nH=1.1937948475726013e8 cm^-3, T=46.052149811917154 K
     * and dt=1.8470203016110297e13 s.  Keep this measured root at the end
     * of the deterministic dictionary; C and free O are normalized to
     * their element totals. */
    abundance[sHI] = 0.0010517724897236018;
    abundance[sHII] = 4.0342846736614977e-12;
    abundance[sH2I] = 0.49946226387603804;
    abundance[sHM] = 9.6731775568793928e-19;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = 0.208526035179115 * deuterium_per_H;
    abundance[sDII] = 3.4235438194198132e-13 * deuterium_per_H;
    abundance[sHDI] = 0.79147396482054266 * deuterium_per_H;
#endif
    abundance[sCI] = 2.849186761876138e-5 * carbon_per_H;
    abundance[sCII] = 2.1800652982451151e-11 * carbon_per_H;
    abundance[sCO] = 0.94388873302540843 * carbon_per_H;
    abundance[sCO2] = 0.056082771866082584 * carbon_per_H;
    abundance[sCOII] = 1.4429740979493491e-18 * carbon_per_H;
    abundance[sCH] = 2.7179738363885452e-9 * carbon_per_H;
    abundance[sCH2] = 5.0111572053791895e-10 * carbon_per_H;

    double reset_free_oxygen = oxygen_per_H - abundance[sCO] -
                               2.0 * abundance[sCO2] - abundance[sCOII];
    abundance[sOI] = 0.561680492026429 * reset_free_oxygen;
    abundance[sOH] = 2.8102534546831752e-5 * reset_free_oxygen;
    abundance[sH2O] = 0.055502032664592256 * reset_free_oxygen;
    abundance[sO2] = 0.19136545331429355 * reset_free_oxygen;
    abundance[sOII] = 1.2120178454368017e-14 * reset_free_oxygen;
    abundance[sOHII] = 2.0877440075656534e-14 * reset_free_oxygen;
    abundance[sH2OII] = 3.7687841210819245e-12 * reset_free_oxygen;
    abundance[sH3OII] = 7.3390222443628987e-6 * reset_free_oxygen;
    abundance[sO2II] = 2.556355989923708e-5 * reset_free_oxygen;
    abundance[sELEC] =
        dmax(abundance[sHII] + abundance[sCII] + abundance[sCOII] +
                 abundance[sOII] + abundance[sOHII] + abundance[sH2OII] +
                 abundance[sH3OII] + abundance[sO2II]
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
                 + abundance[sDII]
#endif
                 - abundance[sHM],
             1.e-80);
    break;
  }
  case CHEM_NEWTON_RESET_MINIMUM_COVER_NEUTRAL_H_DII: {
    /* Minimum-set-cover CI/H2O + neutral-H/DII corner.  With the same
     * within-basin recovery policy in teacher and direct replay, it covers
     * samples 5168, 6447, 38946 and 95809 in 14--20 iterations. */
    const double reset_d_trace = 1.e-4;
    const double reset_h_trace = 1.e-16;
    const double reset_co_trace = 1.e-16;
    abundance[sHM] = 1.e-8;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDII] = deuterium_per_H / (1.0 + 2.0 * reset_d_trace);
    abundance[sDI] = abundance[sHDI] = reset_d_trace * abundance[sDII];
#endif
    abundance[sCI] = carbon_per_H / (1.0 + 3.0 * reset_co_trace);
    abundance[sCII] = abundance[sCO] = abundance[sCO2] =
        reset_co_trace * abundance[sCI];
    double reset_free_oxygen =
        oxygen_per_H - abundance[sCO] - 2.0 * abundance[sCO2];
    abundance[sH2O] = reset_free_oxygen / (1.0 + 4.0 * reset_co_trace);
    abundance[sOI] = abundance[sOH] = abundance[sO2] =
        reset_co_trace * abundance[sH2O];
    abundance[sCOII] = abundance[sCH] = abundance[sCH2] = 0.0;
    abundance[sOII] = abundance[sOHII] = abundance[sH2OII] = 0.0;
    abundance[sH3OII] = abundance[sO2II] = 0.0;
    double reset_available_hydrogen = 1.0 - abundance[sHM]
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
                                      - abundance[sHDI]
#endif
                                      - abundance[sOH] - 2.0 * abundance[sH2O];
    abundance[sHI] = reset_available_hydrogen / (1.0 + 3.0 * reset_h_trace);
    abundance[sHII] = abundance[sH2I] = reset_h_trace * abundance[sHI];
    abundance[sELEC] = dmax(abundance[sHII] + abundance[sCII]
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
                                + abundance[sDII]
#endif
                                - abundance[sHM],
                            1.e-80);
    break;
  }
  case CHEM_NEWTON_RESET_MINIMUM_COVER_SECOND: {
    /* Second minimum-set-cover corner; covers sample 66332 in 12 direct
     * Newton iterations. */
    const double reset_trace_fraction = 1.e-8;
    const double reset_h_trace = 1.e-8;
    abundance[sHM] = 1.e-30;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
    abundance[sDI] = deuterium_per_H / (1.0 + 2.0e-16);
    abundance[sDII] = abundance[sHDI] = 1.e-16 * abundance[sDI];
#endif
    abundance[sCI] = carbon_per_H / (1.0 + 3.0 * reset_trace_fraction);
    abundance[sCII] = abundance[sCO] = abundance[sCO2] =
        reset_trace_fraction * abundance[sCI];
    double reset_free_oxygen =
        oxygen_per_H - abundance[sCO] - 2.0 * abundance[sCO2];
    abundance[sH2O] = reset_free_oxygen / (1.0 + 4.0 * reset_trace_fraction);
    abundance[sOI] = abundance[sOH] = abundance[sO2] =
        reset_trace_fraction * abundance[sH2O];
    abundance[sCOII] = abundance[sCH] = abundance[sCH2] = 0.0;
    abundance[sOII] = abundance[sOHII] = abundance[sH2OII] = 0.0;
    abundance[sH3OII] = abundance[sO2II] = 0.0;
    double reset_available_hydrogen = 1.0 - abundance[sHM]
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
                                      - abundance[sHDI]
#endif
                                      - abundance[sOH] - 2.0 * abundance[sH2O];
    abundance[sH2I] = reset_available_hydrogen / (2.0 + 2.0 * reset_h_trace);
    abundance[sHI] = abundance[sHII] = reset_h_trace * abundance[sH2I];
    abundance[sELEC] = dmax(abundance[sHII] + abundance[sCII]
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
                                + abundance[sDII]
#endif
                                - abundance[sHM],
                            1.e-80);
    break;
  }
  default:
    break;
  }
}
#endif
