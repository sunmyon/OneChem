#include "solver/fixed_rate_solver.hpp"
#include "thermodynamics/thermodynamics.h"
#include <math.h>
#include <string.h>

/* This file is deliberately host-facing.  These headers must not leak back
 * through chemistry_driver.cc or any other core module. */
#include "allvars.h"

#include "chemistry_constants.h"
#include "include/chemistry/chemistry.h"
#include "chemistry_core.h"

#include "chemistry_standalone_adapter.h"
#include "chemistry_standalone_types.h"
#include "chemistry_core.h"
#include "chemistry_solver.h"
#include "reaction_network.h"
#include "reaction_rates.h"
#include "standalone_math.h"



void ChemistryStandaloneAdapter::configure(const ChemRunView *run,
                                    const ChemStandaloneUnits *units)
{
  standalone_step_is_prepared = false;
  if(run == NULL || units == NULL || !(units->specific_energy_cgs > 0.0)) {
    standalone_run = {};
    standalone_run_is_configured = false;
    return;
  }

  standalone_run = *run;
  standalone_units = *units;
  standalone_run_is_configured = true;
}

bool ChemistryStandaloneAdapter::set_timescale_safety_factor(double value)
{
  if(!standalone_run_is_configured || !isfinite(value) || value <= 0.0)
    return 0;
  standalone_run.timescale_safety_factor = value;
  return 1;
}

void ChemistryStandaloneAdapter::prepare_step(const ChemGlobalStep *step)
{
  if(step == NULL) {
    standalone_step_is_prepared = false;
    return;
  }

  standalone_step = *step;
  standalone_step_is_prepared = true;
}

bool ChemistryStandaloneAdapter::adapter_is_ready() const
{
  return standalone_run_is_configured && standalone_step_is_prepared;
}

void ChemistryStandaloneAdapter::import_environment(const chemdata_in *input,
                               ChemEnvironment *environment)
{
  *environment = {};
  environment->run = &standalone_run;
  environment->global = &standalone_step;
  environment->rho_cgs = input->rho_cgs;
#ifdef METALLICITY
  environment->metallicity = input->Metallicity;
#endif
  environment->composition = chemistry_default_composition(environment->metallicity);
#ifdef LW_RADIATION_LOCAL
  environment->J21 = input->J21;
  environment->rate_Hminus_pd = input->rate_Hminus_pd;
  environment->rate_H2_diss = input->rate_H2_diss;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
  environment->rate_HD_diss = input->rate_HD_diss;
#endif
#if CHEMISTRY_DUST_COOLING
  environment->G0 = input->G0;
#endif
#endif
#ifdef THERMAL_FEEDBACK
  environment->stellar_radiation_flux = input->stellar_rad_flux;
#endif
#ifdef IONIZING_PHOTON
  environment->photoionization_rate_HI = input->k22;
  environment->photoheating_rate_HI = input->piHI;
#endif
#ifdef CHEMISTRY_SPECIES_HELIUM
  environment->photoionization_rate_HeI = input->photoionization_rate_HeI;
  environment->photoheating_rate_HeI = input->photoheating_rate_HeI;
  environment->photoionization_rate_HeII = input->photoionization_rate_HeII;
  environment->photoheating_rate_HeII = input->photoheating_rate_HeII;
#endif
#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  for(int stage = 0; stage < 3; stage++) {
    environment->photoionization_rate_C[stage] = input->photoionization_rate_C[stage];
    environment->photoheating_rate_C[stage] = input->photoheating_rate_C[stage];
    environment->photoionization_rate_O[stage] = input->photoionization_rate_O[stage];
    environment->photoheating_rate_O[stage] = input->photoheating_rate_O[stage];
  }
  environment->rate_CO_diss = input->rate_CO_diss;
#endif
  environment->ID = input->ID;
}

void ChemistryStandaloneAdapter::import_state(const chemdata_out *output, ChemState *state)
{
  memset(state->abund, 0, sizeof(state->abund));
  memcpy(state->abund, output->Abund, sizeof(output->Abund));
  state->utherm_cgs =
      output->Utherm * standalone_units.specific_energy_cgs;
  state->gamma = output->Gamma;
}

void ChemistryStandaloneAdapter::export_state(const ChemState *state, chemdata_out *output)
{
  memcpy(output->Abund, state->abund, sizeof(output->Abund));
  output->Utherm =
      state->utherm_cgs / standalone_units.specific_energy_cgs;
  output->Gamma = state->gamma;
}

void ChemistryStandaloneAdapter::export_workspace(const ChemWorkspace *workspace,
                             chemdata_out *output)
{
  output->t_cool = standalone_min(fabs(workspace->evaluation.t_cool_rad),
                                  fabs(workspace->evaluation.t_cool_chem));
  output->t_chem = fabs(workspace->evaluation.t_chem);
  output->Tdust = workspace->continuum.dust_temperature;
  output->kappa_dust = workspace->continuum.dust_kappa_planck;
  output->tau_cont = workspace->continuum.tau;
  output->continuum_reduction_factor = workspace->continuum.reduction_factor;
  memcpy(output->forward_rates, workspace->rates.forward,
         sizeof(output->forward_rates));
  memcpy(output->inverse_rates, workspace->rates.inverse,
         sizeof(output->inverse_rates));
  output->diagnostics = workspace->diagnostics;
}

int ChemistryStandaloneAdapter::advance(int mode, const chemdata_in *input,
                         chemdata_out *output, double dtime)
{
  if(!adapter_is_ready())
    return 1;
#ifdef CHEMISTRY_PROFILE
  const double profile_timer = profile_start();
#endif
  ChemEnvironment environment = {0};
  ChemState state;
  ChemWorkspace workspace{};

  import_environment(input, &environment);
  import_state(output, &state);
  workspace.diagnostics_enabled = input->flag_print;

  auto status = chemistry::Driver::import_composition(ChemistryCellEnvironment{}, environment, state);
  if(status == CHEMISTRY_STATUS_OK)
    status = chemistry::Driver{}.advance(environment, dtime, state, workspace, mode);
  if(status == CHEMISTRY_STATUS_OK) {
    export_state(&state, output);
    export_workspace(&workspace, output);
  }

#ifdef CHEMISTRY_PROFILE
  profile_end(CHEM_PROFILE_TOTAL, profile_timer);
#endif
  /* Preserve the historical standalone ABI: zero succeeds, one fails. */
  return status == CHEMISTRY_STATUS_OK ? 0 : 1;
}

int ChemistryStandaloneAdapter::solve_fixed(const chemdata_in *input,
                                 chemdata_out *output,
                                 double temperature, double dtime)
{
  if(!adapter_is_ready())
    return 0;
  ChemEnvironment environment = {0};
  ChemState state;
  ChemWorkspace workspace{};
  ChemStepData step;

  import_environment(input, &environment);
  import_state(output, &state);
  workspace.diagnostics_enabled = input->flag_print;
  workspace.thermodynamics.temperature = temperature;
  workspace.thermodynamics.molecular_weight =
      chemistry_molecular_weight(state.abund, environment.composition.He_number_fraction);
  workspace.evaluation.t_cool_rad = MAX_REAL_NUMBER;
  workspace.evaluation.t_cool_chem = MAX_REAL_NUMBER;
  workspace.evaluation.t_chem = MAX_REAL_NUMBER;
  chemistry::Driver::prepare_cell(environment, state, temperature, dtime, step);

  const int status = chemistry::FixedRateSolver{}.advance(
      environment, step, state, workspace, dtime, {}) == CHEMISTRY_STATUS_OK;
  export_state(&state, output);
  export_workspace(&workspace, output);
  return status;
}

int ChemistryStandaloneAdapter::equilibrium_abundances(const chemdata_in *input,
                                     const chemdata_out *output,
                                     double temperature, double dtime,
                                     double *full_abundance)
{
  if(!adapter_is_ready())
    return 0;
  ChemEnvironment environment = {0};
  ChemState state;
  ChemWorkspace workspace{};
  ChemStepData step;

  import_environment(input, &environment);
  import_state(output, &state);
  workspace.thermodynamics.temperature = temperature;
  workspace.thermodynamics.molecular_weight =
      chemistry_molecular_weight(state.abund, environment.composition.He_number_fraction);
  chemistry::Driver::prepare_cell(environment, state, temperature, dtime, step);
  chemistry::ReactionRateEvaluator(environment, state, workspace).evaluate(step);

  for(int species = 0; species < N_SP; species++)
    full_abundance[species] = state.abund[species] / environment.composition.H_number_fraction;
  return chemistry_update_intermediate_equilibrium_species(
      CHEM_REACTION_IMPLICIT, environment.composition.H_number_fraction * environment.rho_cgs / PROTONMASS,
      full_abundance, &workspace.rates);
}

int ChemistryStandaloneAdapter::solve_fixed_guess(const chemdata_in *input,
                                       chemdata_out *output,
                                       double temperature, double dtime,
                                       const double *newton_guess,
                                       int max_iterations)
{
  if(!adapter_is_ready())
    return 0;
  ChemEnvironment environment = {0};
  ChemState state;
  ChemWorkspace workspace{};
  ChemStepData step;
  double full_guess[N_SP] = {0};

  import_environment(input, &environment);
  import_state(output, &state);
  workspace.diagnostics_enabled = input->flag_print;
  memcpy(full_guess, newton_guess, sizeof(output->Abund));
  workspace.thermodynamics.temperature = temperature;
  workspace.thermodynamics.molecular_weight =
      chemistry_molecular_weight(state.abund, environment.composition.He_number_fraction);
  workspace.evaluation.t_cool_rad = MAX_REAL_NUMBER;
  workspace.evaluation.t_cool_chem = MAX_REAL_NUMBER;
  workspace.evaluation.t_chem = MAX_REAL_NUMBER;
  chemistry::Driver::prepare_cell(environment, state, temperature, dtime, step);

  const int status = chemistry::FixedRateSolver{}.advance(
      environment, step, state, workspace, dtime, {full_guess, max_iterations, 0, 0}) == CHEMISTRY_STATUS_OK;
  export_state(&state, output);
  export_workspace(&workspace, output);
  return status;
}
