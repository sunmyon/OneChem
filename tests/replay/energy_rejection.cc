// Gas 5286294 at sync point 4520. The final chemical solve can fail after
// a small secant correction. Never publish that failed trial as a solution.
#include <chemistry/chemistry.h>
#include "chemistry_model.hpp"
#include "species.h"
#include "solver/fixed_rate_solver.hpp"
#include "reaction_rates.h"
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
  if(!(std::abs(solved.abund[sHM] / h / 6.48869916e-8 - 1.) < 1.e-5 &&
       std::abs(solved.abund[sHII] / h / 0.0237397176 - 1.) < 1.e-5))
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
      if(std::abs(y[sHM] / h / 6.48867e-8 - 1.) > 1.e-3 ||
         std::abs(y[sHII] / h / 0.0237397 - 1.) > 1.e-3 ||
         std::abs(state.specific_thermal_energy_cgs / 2.735313e12 - 1.) > 1.e-4 ||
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

int main()
{
  ChemistryConfig config{};
  chemistry_config_defaults(&config);
  config.table_root = "src/chemistry";
  config.timescale_safety_factor = 0.1;
  auto model = chemistry::Model::create(config);
  if(model.status != CHEMISTRY_STATUS_OK || !check(*model.model, false)
     || !check(*model.model, true)) return 1;
  std::puts("PASS: Newton without restarts, charge boundary and energy trial checks");
}
