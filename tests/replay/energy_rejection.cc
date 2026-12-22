// Gas 5286294 at sync point 4520. The final chemical solve can fail after
// a small secant correction. Never publish that failed trial as a solution.
#include <chemistry/chemistry.h>
#include "chemistry_model.hpp"
#include "species.h"
#include "solver/fixed_rate_solver.hpp"
#include "reaction_rates.h"
#include "thermodynamics.h"
#include <cmath>
#include <cstdio>
#include <cstring>

static bool check_fixed_temperature(const chemistry::Model &model,
                                    const ChemistryGlobalEnvironment &global,
                                    const ChemistryCellEnvironment &cell,
                                    const ChemistryState &state)
{
  // Reproduce the final fixed-T trial without any Newton restarts.
  ChemGlobalStep epoch{};
  epoch.cmb_temperature = global.cmb_temperature;
  epoch.scale_factor = global.scale_factor;
  ChemEnvironment env{};
  env.run = &model.run();
  env.global = &epoch;
  env.rho_cgs = cell.density_cgs;
  env.rate_Hminus_pd = cell.local_rate_Hminus_pd;
  env.rate_H2_diss = cell.local_rate_H2_diss;
  env.J21 = cell.local_J21;
  env.photoionization_rate_HI = cell.photoionization_rate_HI;
  env.photoionization_rate_HeI = cell.photoionization_rate_HeI;
  env.photoionization_rate_HeII = cell.photoionization_rate_HeII;
  ChemState old{};
  std::memcpy(old.abund, state.abundances, sizeof old.abund);
  old.utherm_cgs = state.specific_thermal_energy_cgs;
  old.gamma = state.gamma;
  if(chemistry::Driver::import_composition(cell, env, old) != CHEMISTRY_STATUS_OK)
    return false;
  ChemStepData rates_step{};
  const double dt = 61669210342732.055, temperature = 26361.482623371892;
  chemistry::Driver::prepare_cell(env, old, 79681.345160367564, dt, rates_step);
  ChemWorkspace work{};
  work.thermodynamics.temperature = temperature;
  chemistry::ReactionRateEvaluator(env, old, work).evaluate(rates_step);
  const chemistry::FixedRateProblem problem(env, rates_step, old, work.rates, temperature, dt);
  chemistry::NewtonScratch scratch{};
  ChemState solved{};
  if(chemistry::FixedRateSolver{}.solve(problem, {nullptr, 64, false, false},
        solved, work, scratch) != CHEMISTRY_STATUS_OK)
    return false;
  const double h = cell.composition.H_number_fraction;
  // Fixed-T reference with the shared CODATA constants and energy conversions.
  if(!(std::abs(solved.abund[sHM] / h / 6.55303026e-8 - 1.) < 1.e-5 &&
       std::abs(solved.abund[sHII] / h / 0.0241853698 - 1.) < 1.e-5))
    return false;

  // At zero charge no signed H- displacement preserves non-negativity.
  // Compare the boundary derivative to the limit from positive charge.
  auto system = problem.seed();
  double slope[2];
  for(int k = 0; k < 2; ++k) {
    auto *a = system.abundance;
    a[sHM] = a[sHeII] = a[sHeIII] = 0.;
    a[sHII] = k ? 1.e-8 : 0.;
    if(!system.conservation.update_algebraic(problem.hydrogen_density(), a, &problem.rates()))
      return false;
    problem.evaluate_rhs(a, scratch.reaction_rhs, scratch.species_production, scratch.species_loss);
    int numerical = 0;
    if(!problem.build_jacobian(system, scratch.reaction_rhs, 1, numerical, scratch.rhs_jacobian))
      return false;
    slope[k] = scratch.rhs_jacobian[sHM][sHM];
  }
  std::printf("H- derivative at zero charge %.12g, interior %.12g\n", slope[0], slope[1]);
  if(!(slope[0] < 0. && std::abs(slope[1] / slope[0] - 1.) < 1.e-4))
    return false;
  return true;
}

static bool check(const chemistry::Model &model, bool nearby)
{
  ChemistryGlobalEnvironment global{};
  global.scale_factor = global.simulation_time = 0.13207156477381005;
  global.comoving_integration = 1;
  global.cmb_temperature = 20.655468152225346;
  ChemistryStepContext step{};
  if(chemistry::Driver::prepare(global, step) != CHEMISTRY_STATUS_OK)
    return false;

  // First replay the measured inputs. The nearby case uses the rates in
  // the next checkpoint and reproduces the false success on Apple silicon.
  ChemistryCellEnvironment cell{};
  cell.diagnostic_id = 5286294;
  cell.composition_mode = CHEMISTRY_COMPOSITION_ELEMENTS;
  cell.composition.H_number_fraction = 0.76000272321894247;
  cell.composition.He_number_fraction = 0.059999771801907381;
  cell.density_cgs = nearby ? 1.9628419787760518e-27 : 1.9628419787760521e-27;
  cell.photoionization_rate_HI = nearby ? 6.6836478430227495e-40 : 2.141413755610807e-44;
  cell.photoheating_rate_HI = nearby ? 1.5161564796524771e-49 : 8.2572490872717445e-54;
  cell.photoionization_rate_HeI = nearby ? 1.578932214979913e-38 : 5.596510350146437e-43;
  cell.photoheating_rate_HeI = nearby ? 3.3070236631222924e-48 : 2.0595504801567688e-52;
  cell.photoionization_rate_HeII = nearby ? 9.03257039534345e-39 : 5.3655143556957299e-41;
  cell.photoheating_rate_HeII = nearby ? 1.5574266035488103e-48 : 1.7181411619983301e-50;
  cell.local_rate_Hminus_pd = nearby ? 1.7163577416962061e-12 : 5.1970851667332285e-13;
  cell.local_rate_H2_diss = nearby ? 2.522917110143498e-14 : 8.4817966045829321e-15;
  cell.local_J21 = nearby ? 0.07152730226516724 : 0.021658275276422501;

  double y[TGCHEM_NUM_ABUNDANCES]{};
  y[sELEC] = 0.00011407450801925734;
  y[sHI] = 0.75988864898681641;
  y[sHII] = 0.00011407412239350379;
  y[sHeI] = 0.059999771416187286;
  y[sHeII] = 3.857200947532391e-10;
  y[sHeIII] = 1.7325716366990843e-20;
  y[sH2I] = 5.3245741149510195e-11;
  y[sHM] = 3.241038947637831e-12;
  double saved[TGCHEM_NUM_ABUNDANCES];
  std::memcpy(saved, y, sizeof y);
  const double u = nearby ? 8090946044921.873 : 8090946044921.874;
  const double gamma = 1.6666666269302368;
  ChemistryState state{y, TGCHEM_NUM_ABUNDANCES, u, gamma};
  ChemWorkspace work{};
  if(!nearby && !check_fixed_temperature(model, global, cell, state))
    return false;
  ChemistryResult result{};
  const ChemistryAdvanceOptions options{CHEMISTRY_MODE_DEFAULT, CHEMISTRY_SOLVER_AUTO};
  const auto status = chemistry::Driver{}.advance(model, step, work, cell,
      61669210342732.055, options, state, result);
  std::printf("nearby=%d status=%d flag=%d u=%g\n", nearby, status,
              result.convergence_flag, state.specific_thermal_energy_cgs);

  // The measured case must recover from the H- charge boundary. Check
  // the single backward Euler step, not a time-subdivided trajectory.
  // The nearby probe may still reject cleanly on other platforms.
  if(status == CHEMISTRY_STATUS_OK) {
    for(double value : y)
      if(!std::isfinite(value) || value < 0.) return false;
    if(!nearby) {
      const double h = cell.composition.H_number_fraction;
      if(std::abs(y[sHM] / h / 6.49271612e-8 - 1.) > 1.e-3 ||
         std::abs(y[sHII] / h / 0.0237701114 - 1.) > 1.e-3 ||
         std::abs(state.specific_thermal_energy_cgs / 2.73513483e12 - 1.) > 1.e-4 ||
         std::abs(y[sHI] + y[sHII] + y[sHM] + 2. * y[sH2I] - h) > 1.e-12 ||
         std::abs(y[sHeI] + y[sHeII] + y[sHeIII] - cell.composition.He_number_fraction) > 1.e-12 ||
         std::abs(y[sELEC] + y[sHM] - y[sHII] - y[sHeII] - 2. * y[sHeIII]) > 1.e-12)
        return false;
    }
    return result.converged && !result.convergence_flag && std::isfinite(state.gamma)
        && std::isfinite(state.specific_thermal_energy_cgs) && state.specific_thermal_energy_cgs > 0.;
  }
  return nearby && status == CHEMISTRY_STATUS_NOT_CONVERGED && !result.converged
      && result.convergence_flag == 1 && result.thermal_energy_change_cgs == 0.
      && state.specific_thermal_energy_cgs == u && state.gamma == gamma
      && std::memcmp(y, saved, sizeof y) == 0;
}

// Reconstructed from the failed step of gas 16719368. Pure H/He,
// no metal abundances to infer. The old 100 K switch skipped the root.
static bool check_cold_cell(const chemistry::Model &model)
{
  ChemistryGlobalEnvironment global{};
  global.scale_factor = global.simulation_time = 0.13062647520229148;
  global.comoving_integration = 1;
  global.cmb_temperature = 20.883974674929796;
  ChemistryStepContext step{};
  if(chemistry::Driver::prepare(global, step) != CHEMISTRY_STATUS_OK)
    return false;

  ChemistryCellEnvironment cell{};
  cell.diagnostic_id = 16719368;
  cell.composition_mode = CHEMISTRY_COMPOSITION_ELEMENTS;
  cell.composition.H_number_fraction = 0.7597650075008796;
  cell.composition.He_number_fraction = 0.06005898490548134;
  cell.density_cgs = 5.745042398398863e-27;
  cell.photoionization_rate_HI = 2.9575836155491554e-49;
  cell.photoheating_rate_HI = 1.140438524605187e-58;
  cell.photoionization_rate_HeI = 7.73676241200104e-48;
  cell.photoheating_rate_HeI = 2.8471768626930775e-57;
  cell.photoionization_rate_HeII = 3.9596124347952976e-48;
  cell.photoheating_rate_HeII = 1.2679444545440722e-57;
  cell.local_rate_Hminus_pd = 1.1336345057122443e-11;
  cell.local_rate_H2_diss = 3.7545074200225764e-14;
  cell.local_J21 = 0.4724295735359192;

  double y[TGCHEM_NUM_ABUNDANCES]{};
  y[sELEC] = 0.026709632981885972;
  y[sHI] = 0.7347701191902161;
  y[sHII] = 0.024992678314447403;
  y[sHeI] = 0.058621715754270554;
  y[sHeII] = 0.001157583319582045;
  y[sHeIII] = 0.00027968583162873983;
  y[sH2I] = 1.104840407606389e-06;
  y[sHM] = 3.154009553529846e-10;
  ChemistryState state{y, TGCHEM_NUM_ABUNDANCES, 507645979.52365863, 1.6666666269302368};
  ChemWorkspace work{};
  ChemistryResult result{};
  const ChemistryAdvanceOptions options{CHEMISTRY_MODE_DEFAULT, CHEMISTRY_SOLVER_AUTO};
  const auto status = chemistry::Driver{}.advance(model, step, work, cell,
      60664883569931.34, options, state, result);
  const double T = chemistry_temperature(y, state.gamma, state.specific_thermal_energy_cgs,
                                         cell.composition.He_number_fraction);
  std::printf("cold gas 16719368 status=%d T=%.9g K\n", status, T);
  return status == CHEMISTRY_STATUS_OK && result.converged && !result.convergence_flag &&
         std::abs(T - 4.849) < 0.01 && std::abs(y[sHII] - 0.0206714) < 1.e-5;
}

int main()
{
  ChemistryConfig config{};
  chemistry_config_defaults(&config);
  config.table_root = "src/chemistry";
  config.timescale_safety_factor = 0.1;
  auto model = chemistry::Model::create(config);
  if(model.status != CHEMISTRY_STATUS_OK || !check(*model.model, false)
     || !check(*model.model, true) || !check_cold_cell(*model.model)) return 1;
  std::puts("PASS: Newton without restarts, charge boundary and energy trial checks");
}
