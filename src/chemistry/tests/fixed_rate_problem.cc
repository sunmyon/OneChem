#include "thermodynamics/thermodynamics.h"
#include "chemistry_model.hpp"
#include "solver/fixed_rate_solver.hpp"
#include "solver/chemistry_solver.h"
#include "solver/chemistry_newton_control.h"
#include "chemistry_core.h"
#include "reaction_network/reaction_rates.h"
#include "cooling/chemistry_cooling.h"
#include "species.h"
#include "chemistry_constants.h"

#include <cmath>
#include <cstdio>
#include <cstring>
#include <type_traits>

static_assert(!std::is_copy_constructible<chemistry::FixedRateProblem>::value,
              "borrowed reference addresses must remain stable");
static_assert(std::is_const<std::remove_pointer_t<decltype(ChemNewtonSystem::initial_abundance)>>::value,
              "Newton must not modify the physical old state");

#define CHECK(condition) do { \
  if(!(condition)) { \
    std::fprintf(stderr, "Fixed-rate contract failed: %s\n", #condition); \
    return 1; \
  } \
} while(0)

int main(int argc, char **argv)
{
  ChemistryConfig config{};
  chemistry_config_defaults(&config);
  config.table_root = argc > 1 ? argv[1] : "src/chemistry";
  auto created = chemistry::Model::create(config);
  CHECK(created.status == CHEMISTRY_STATUS_OK);
  ChemGlobalStep global{};
  global.cmb_temperature = 2.7255;
  global.scale_factor = 1.;
  ChemEnvironment environment{};
  environment.run = &created.model->run();
  environment.global = &global;
  environment.rho_cgs = 1.e3 * PROTONMASS / XH;
  environment.metallicity = 1.e-4;
  ChemState initial{};
  for(std::size_t i = 0; i < chemistry_element_conservation_count; ++i) {
    const auto &element = chemistry_element_conservation[i];
    initial.abund[element.reservoirs[0]] =
        element.total_per_hydrogen * XH *
        (element.metallicity_scaled ? environment.metallicity : 1.);
  }
#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  // Deliberately independent of the dust metallicity. CO2 carries two O nuclei.
  initial.abund[sCI] = 1.e-8 * XH;
  initial.abund[sOI] = 2.e-8 * XH;
  initial.abund[sCO] = 2.e-9 * XH;
  initial.abund[sCO2] = 4.e-9 * XH;
#endif
  initial.abund[sHII] = 1.e-4 * XH;
  initial.abund[sH2I] = 1.e-3 * XH;
  initial.abund[sHM] = 1.e-20 * XH;
  initial.abund[sHI] -= initial.abund[sHII] + 2. * initial.abund[sH2I] + initial.abund[sHM];
  initial.abund[sELEC] = chemistry_net_charge(initial.abund);
  const double temperature = 1.e4, dt = 1.e4;
  initial.gamma = chemistry_gamma_from_abundances(initial.abund, temperature);
  initial.utherm_cgs = temperature * BOLTZMANN /
      ((initial.gamma - 1.) * PROTONMASS * chemistry_molecular_weight(initial.abund));
#ifdef CHEMISTRY_SPECIES_HELIUM
  // Float storage can round the dominant stage up to the entire He budget.
  // Change the dominant stage between builds and preserve both trace stages.
  const SPECIES helium[] = {sHeI, sHeII, sHeIII};
  ChemConservationSystem conservation;
  for(int i = 0; i < 3; ++i) {
    auto cell = initial;
    const auto dominant = helium[i], minor = helium[(i + 1) % 3], trace = helium[(i + 2) % 3];
    cell.abund[minor] = 1.e-9f;
    cell.abund[trace] = 1.e-10f;
    cell.abund[dominant] = static_cast<float>(XHe - cell.abund[minor] - cell.abund[trace]);
    for(double &value : cell.abund)
      value /= XH;
    CHECK(conservation.build(cell.abund, cell.abund));
    CHECK(conservation.project(cell.abund));
    CHECK(conservation.dependent(dominant));
    CHECK(cell.abund[minor] == 1.e-9f / XH && cell.abund[trace] == 1.e-10f / XH);
    CHECK(std::fabs(cell.abund[sHeI] + cell.abund[sHeII] + cell.abund[sHeIII] - XHe / XH) < 1.e-14);
    CHECK(std::fabs(chemistry_net_charge(cell.abund)) < 1.e-14);
  }
#endif
  ChemWorkspace prepared{};
  prepared.thermodynamics.temperature = temperature;
  ChemStepData step{};
#ifdef IONIZING_PHOTON
  // Strong irradiation must preserve both input rates even when k22 * dt > 1.
  auto irradiated = environment;
  irradiated.photoionization_rate_HI = 1.e-3;
  irradiated.photoheating_rate_HI = 5.e-15;
  chemistry::Driver::prepare_cell(irradiated, initial, temperature, dt, step);
  CHECK(step.k22 == irradiated.photoionization_rate_HI);
  CHECK(step.piHI == irradiated.photoheating_rate_HI);
#endif
  chemistry::Driver::prepare_cell(environment, initial, temperature, dt, step);
  chemistry::ReactionRateEvaluator evaluator(environment, initial, prepared);
  evaluator.evaluate(step);
  evaluator.evaluate_timescale();
  const auto first_rates = prepared.rates;
#ifdef CHEMISTRY_SPECIES_HELIUM
  // A rounded-down HeIII must not inflate trace HeII in the Newton seed.
  auto ionized = initial;
  ionized.abund[sHeI] = 2.e-9f;
  ionized.abund[sHeII] = 1.e-10f;
  ionized.abund[sHeIII] = static_cast<float>(XHe - ionized.abund[sHeI] - ionized.abund[sHeII]);
  ionized.abund[sELEC] += ionized.abund[sHeII] + 2. * ionized.abund[sHeIII];
  const chemistry::FixedRateProblem ionized_problem(
      environment, step, ionized, first_rates, temperature, dt);
  CHECK(ionized_problem.valid());
  CHECK(ionized_problem.seed().abundance[sHeII] == ionized.abund[sHeII] / XH);
#endif
  // Force a negative HII and then a negative reconstructed HI. Neither
  // violation may shorten an admissible H2 update over the same interval.
  const double hii_changes[] = {-2. * initial.abund[sHII] / XH, 1.25};
  for(double change : hii_changes) {
    auto cell = initial;
    for(double &value : cell.abund)
      value /= XH;
    ChemConservationSystem constraints;
    CHECK(constraints.build(cell.abund, cell.abund, CHEM_REACTION_EXPLICIT));
    double delta[N_SP] = {};
    delta[sHII] = change;
    delta[sH2I] = 1.e-5;
    const double expected_h2 = cell.abund[sH2I] + delta[sH2I];
    CHECK(chemistry_explicit_apply_step(1.e3, cell.abund, delta, &first_rates, &constraints));
    CHECK(cell.abund[sH2I] == expected_h2);
    CHECK(delta[sHII] * change > 0. && std::fabs(delta[sHII]) < std::fabs(change));
    for(double value : cell.abund)
      CHECK(std::isfinite(value) && value >= 0.);
    CHECK(std::fabs(chemistry_net_charge(cell.abund)) < 1.e-12);
    for(int row = 0; row < constraints.constraint_count(); ++row) {
      double total = 0.;
      for(int species = 0; species < N_SP; ++species)
        total += constraints.weight(row, species) * cell.abund[species];
      CHECK(std::fabs(total - constraints.constraint_total(row)) < 1.e-12);
    }
  }
#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  // A trace CO2 overshoot must leave the hydrogen ionization step intact.
  {
    auto cell = initial;
    for(double &value : cell.abund)
      value /= XH;
    cell.abund[sCO2] = 4.5e-24;
    ChemConservationSystem constraints;
    CHECK(constraints.build(cell.abund, cell.abund, CHEM_REACTION_EXPLICIT));
    double delta[N_SP] = {};
    delta[sCO2] = -3.4e-23;
    delta[sHII] = 0.02;
    const double expected_hii = cell.abund[sHII] + delta[sHII];
    CHECK(chemistry_explicit_apply_step(1.e3, cell.abund, delta, &first_rates, &constraints));
    CHECK(cell.abund[sHII] == expected_hii);
    CHECK(cell.abund[sCO2] >= 0. && cell.abund[sCO2] < 4.5e-24);
    CHECK(std::fabs(chemistry_net_charge(cell.abund)) < 1.e-12);
  }
#endif
  // Both selectable explicit update orders must preserve a physical state.
  auto explicit_state = initial;
  auto explicit_workspace = prepared;
  CHECK(chemistry::ExplicitSolver{}.solve(environment, step, explicit_state,
                                         explicit_workspace, 1.0) == CHEMISTRY_STATUS_OK);
  for(double abundance : explicit_state.abund)
    CHECK(std::isfinite(abundance) && abundance >= 0.0);
  CHECK(std::fabs(chemistry_net_charge(explicit_state.abund)) < 1.e-12);
  for(int element = 0; element < CHEM_ELEMENT_COUNT; ++element) {
    double before = 0., after = 0.;
    for(int species = 0; species < N_SP; ++species) {
      const int nuclei = chemistry_species_definition(static_cast<SPECIES>(species))->nuclei[element];
      before += nuclei * initial.abund[species];
      after += nuclei * explicit_state.abund[species];
    }
    CHECK(std::fabs(after - before) <= 1.e-10 * std::fmax(before, 1.e-30));
  }

  const double first_timescale = prepared.evaluation.t_chem;
  const double first_energy_rate = prepared.evaluation.rhoU_dot_chem;
  auto other_environment = environment;
  other_environment.rho_cgs *= 3.;
  ChemWorkspace other_workspace{};
  other_workspace.thermodynamics.temperature = 300.;
  chemistry::ReactionRateEvaluator other(other_environment, initial, other_workspace);
  other.evaluate(step);
  other.evaluate_timescale();
  CHECK(std::memcmp(&first_rates, &prepared.rates, sizeof(first_rates)) == 0);
  CHECK(prepared.evaluation.t_chem == first_timescale);
  CHECK(prepared.evaluation.rhoU_dot_chem == first_energy_rate);
  // Interleaved evaluation must not retain a different cell's inputs.
  evaluator.evaluate(step);
  evaluator.evaluate_timescale();
  CHECK(std::memcmp(&first_rates, &prepared.rates, sizeof(first_rates)) == 0);
  CHECK(prepared.evaluation.t_chem == first_timescale);
  CHECK(prepared.evaluation.rhoU_dot_chem == first_energy_rate);

  // Cooling sessions borrow independent workspaces and share immutable Model data.
  auto cooling_work = prepared;
  auto other_cooling_work = other_workspace;
  chemistry::CoolingEvaluator cooling(environment, initial, cooling_work);
  chemistry::CoolingEvaluator other_cooling(other_environment, initial, other_cooling_work);
  CHECK(cooling.radiative(step) == CHEMISTRY_STATUS_OK);
  CHECK(cooling.chemical(0., initial.abund) == CHEMISTRY_STATUS_OK);
  const double radiative_rate = cooling_work.evaluation.rhoU_dot_rad;
  const double chemical_rate = cooling_work.evaluation.rhoU_dot_chem;
  CHECK(std::isfinite(radiative_rate) && std::isfinite(chemical_rate));
  CHECK(other_cooling.radiative(step) == CHEMISTRY_STATUS_OK);
  CHECK(other_cooling.chemical(0., initial.abund) == CHEMISTRY_STATUS_OK);
  CHECK(cooling_work.evaluation.rhoU_dot_rad == radiative_rate);
  CHECK(cooling_work.evaluation.rhoU_dot_chem == chemical_rate);
  CHECK(cooling.radiative(step) == CHEMISTRY_STATUS_OK);
  CHECK(cooling.chemical(0., initial.abund) == CHEMISTRY_STATUS_OK);
  CHECK(cooling_work.evaluation.rhoU_dot_rad == radiative_rate);
  CHECK(cooling_work.evaluation.rhoU_dot_chem == chemical_rate);
  CHECK(cooling.chemical(dt, initial.abund) == CHEMISTRY_STATUS_OK);
  CHECK(std::isfinite(cooling_work.evaluation.rhoU_dot_chem));
  other_cooling_work.thermodynamics.temperature = 1.e7;
  CHECK(other_cooling.high_temperature(step) == CHEMISTRY_STATUS_OK);
  CHECK(std::isfinite(other_cooling_work.evaluation.rhoU_dot_rad));
  auto invalid_environment = environment;
  invalid_environment.run = nullptr;
  CHECK(chemistry::CoolingEvaluator(invalid_environment, initial, cooling_work).radiative(step)
        == CHEMISTRY_STATUS_INVALID_ARGUMENT);
  const chemistry::FixedRateProblem problem(
      environment, step, initial, prepared.rates, temperature, dt);
  CHECK(problem.valid());
  const auto reference = problem.reference();
  const auto rates = problem.rates();
  const auto physical_initial = initial;
  // A caller can reuse its inputs without changing the frozen problem.
  initial = {};
  step = {};
  global.cmb_temperature = 999.;
  environment.rho_cgs *= 2.;
  prepared.rates = {};
  CHECK(problem.environment().global->cmb_temperature == 2.7255);
  CHECK(problem.environment().rho_cgs != environment.rho_cgs);
  CHECK(std::memcmp(&rates, &problem.rates(), sizeof(rates)) == 0);

  chemistry::NewtonScratch scratch;
  chemistry::FixedRateSolver solver;
  chemistry::FixedRateOptions options;
  options.report_failure = 0;
  ChemState first{}, second{};
  ChemWorkspace work1{}, work2{};
  CHECK(solver.solve(problem, options, first, work1, scratch) == CHEMISTRY_STATUS_OK);
  CHECK(solver.solve(problem, options, second, work2, scratch) == CHEMISTRY_STATUS_OK);
  CHECK(std::memcmp(first.abund, second.abund, sizeof(first.abund)) == 0);
#ifdef CHEMISTRY_SPECIES_CARBON_OXYGEN
  for(auto element : {CHEM_ELEMENT_C, CHEM_ELEMENT_O}) {
    double total = 0.;
    for(int j = 0; j < N_SP; ++j)
      total += chemistry_species_definition(static_cast<SPECIES>(j))->nuclei[element] * first.abund[j];
    const double expected = XH * (element == CHEM_ELEMENT_C ? 1.6e-8 : 3.e-8);
    CHECK(std::fabs(total - expected) < 1.e-10 * expected);
  }
#endif
  CHECK(first.gamma == physical_initial.gamma);
  CHECK(first.utherm_cgs == physical_initial.utherm_cgs);
  CHECK(work1.evaluation.rhoU_dot_chem == work2.evaluation.rhoU_dot_chem);
  CHECK(std::memcmp(&reference, &problem.reference(), sizeof(reference)) == 0);

  options.max_iterations = 0;
  options.allow_restarts = 0;
  CHECK(solver.solve(problem, options, second, work2, scratch) == CHEMISTRY_STATUS_INVALID_ARGUMENT);
  CHECK(std::memcmp(second.abund, physical_initial.abund, sizeof(second.abund)) == 0);
  CHECK(std::memcmp(&reference, &problem.reference(), sizeof(reference)) == 0);
  options.max_iterations = 3000;
  options.allow_restarts = 1;
  CHECK(solver.solve(problem, options, second, work2, scratch) == CHEMISTRY_STATUS_OK);
  CHECK(std::memcmp(first.abund, second.abund, sizeof(first.abund)) == 0);
  auto invalid_initial = physical_initial;
  invalid_initial.abund[sHI] = -1.;
  const chemistry::FixedRateProblem invalid(
      problem.environment(), problem.step(), invalid_initial,
      problem.rates(), temperature, dt);
  CHECK(!invalid.valid());
  CHECK(solver.solve(invalid, options, second, work2, scratch) == CHEMISTRY_STATUS_INCOMPATIBLE_STATE);
  CHECK(std::memcmp(second.abund, invalid_initial.abund, sizeof(second.abund)) == 0);
  std::puts("PASS: fixed-rate snapshots, independent sessions and failure recovery");
  return 0;
}
