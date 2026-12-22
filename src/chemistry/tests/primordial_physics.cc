#include "chemistry_model.hpp"
#include "chemistry_core.h"
#include "chemistry_constants.h"
#include "chemistry_tables.h"
#include "chemistry_solver.h"
#include "thermodynamics.h"
#include "hydrogen_partition.hpp"
#include "forward_rates.h"
#include "reaction_rates.h"
#include "cooling_func.h"
#include "H2cooling.h"
#include "chemistry_cooling.h"
#include <cmath>
#include <cstdio>

#define CHECK(expr) do { if(!(expr)) { std::fprintf(stderr, "line %d: %s\n", __LINE__, #expr); return 1; } } while(0)

int main(int argc, char **argv)
{
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
  // Signed energy transfer per HD molecule, positive for heating.
  const auto hd = [](double nH, double yHI, double T, double cmb) {
    constexpr double yHD = 4.e-10;
    return HD_cooling_GP12(nH, T, cmb, yHI, yHD, 0) / (nH * yHD);
  };
  CHECK(hd(0.1, 1., 100., 57.3) < 0.);
  CHECK(hd(0.1, 1., 40., 57.3) > 0.);
  for(double nH : {0.1, 1., 10., 1.e5, 1.e7, 1.e9}) {
    for(double T : {40., 57.3, 100., 500.})
      CHECK(hd(nH, 0.6, T, T) == 0.);
    const double net = hd(nH, 0.6, 100., 57.3);
    CHECK(net < 0.);
    CHECK(net == -hd(nH, 0.6, 57.3, 100.));
    CHECK(std::abs((hd(nH, 0.6, 100., 0.) - hd(nH, 0.6, 57.3, 0.)) / net - 1.) < 1.e-12);
  }
  for(double T : {40., 100.}) {
    const double limit = hd(1., 1., T, 57.3);
    CHECK(std::abs(hd(0.1, 1., T, 57.3) / limit - 0.1) < 1.e-7);
    CHECK(std::abs(hd(1. + 1.e-8, 1., T, 57.3) / limit - 1.) < 1.e-7);
  }
  // The LTE blend depends on total nH. Subtract its value at zero HI
  // to isolate the low-density term for a partially ionized cell.
  const double base = hd(10., 0., 100., 57.3);
  CHECK(std::abs((hd(10., 0.01, 100., 57.3) - base) /
                 (hd(10., 0.1, 100., 57.3) - base) - 0.1) < 1.e-12);
#endif
  ChemistryConfig config{};
  chemistry_config_defaults(&config);
  config.table_root = argc > 1 ? argv[1] : "src/chemistry";
  auto created = chemistry::Model::create(config);
  CHECK(created.status == CHEMISTRY_STATUS_OK);
  ChemGlobalStep global{};
  global.scale_factor = 1.;
  global.cmb_temperature = 21. * T_CMB0;
  ChemEnvironment env{};
  env.global = &global;
  env.run = &created.model->run();
  env.composition = chemistry_default_composition(0.);
  const double H = env.composition.H_number_fraction;
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
  // Isolate D + H2 -> H + HD. All changes must use one reaction extent,
  // even when a single step converts a substantial fraction of the D.
  {
    ChemRates rates{};
    rates.network=env.run->network;
    rates.forward[35]=1.e-10;
    double y[N_SP]={};
    y[sDI]=env.composition.D_number_fraction/H;
    y[sH2I]=0.1;
    y[sHI]=1.-2.*y[sH2I];
#ifdef CHEMISTRY_SPECIES_HELIUM
    y[sHeI]=env.composition.He_number_fraction/H;
#endif
    const double d=y[sDI], h=y[sHI], m=y[sH2I];
    CHECK(chemistry::ExplicitSolver::update_simultaneously(1.e8,1000.,y,&rates,env.composition));
    const double extent=10.*d*m/(1.+10.*(d+m));
    CHECK(std::abs(y[sHDI]-extent)<1.e-14);
    CHECK(std::abs(y[sHI]-h-extent)<1.e-14);
    CHECK(std::abs(y[sH2I]-m+extent)<1.e-14);
    CHECK(std::abs(y[sDI]-d+extent)<1.e-14);
    CHECK(std::abs(chemistry_net_charge(y))<1.e-14);
  }
#endif
  const double He = env.composition.He_number_fraction;
  CHECK(std::abs(H + 4.*He - 1.) < 1.e-14);
  CHECK(std::abs(kJ_per_mol_to_eV - 0.01036426965626) < 1.e-13);
  CHECK(std::abs(eV_to_K - 11604.51812) < 1.e-5);
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
  const auto &hd_rates = *env.run->rate_tables;
  for(int i=0; i<N_T; ++i) {
    for(int id : {35, 37, 38, 39}) {
      const double k = hd_rates.forward[id][i];
      CHECK(std::isfinite(k) && k >= 0.);
    }
  }
  for(double temp : {100., 200., 500., 1000., 2000., 5000.}) {
    const double a = forward_rate_table[35](temp), b = forward_rate_table[37](temp);
    const double c = forward_rate_table[38](temp), d = forward_rate_table[39](temp);
    std::printf("HD T=%g k35=%.10g k37=%.10g K1=%.10g K2=%.10g\n", temp,a,b,a/c,b/d);
#if CHEMISTRY_HD_GP1998
    CHECK(a == 9.e-11*std::exp(-3876./temp));
    CHECK(b == (CHEMISTRY_HIRANO ? 1.6e-9 : 2.1e-9));
    CHECK(c == 3.2e-11*std::exp(-3624./temp));
    CHECK(d == 1.e-9*std::exp(-464./temp));
#else
    const double x = std::log10(temp);
    CHECK(std::abs(b/(1.e-9*(0.417 + 0.846*x - 0.137*x*x))-1.) < 1.e-12);
    if(temp == 100.) CHECK(std::abs(a/3.6738718211531e-23-1.) < 1.e-11);
    if(temp >= 2000.) CHECK(std::abs(a/(3.17e-10*std::exp(-5207./temp))-1.) < 1.e-12);
    // Reference ratios from ARCHE primordial partition functions.
    if(temp == 100.) CHECK(std::abs(a/c/120.22669887-1.) < 1.e-8);
    if(temp == 1000.) CHECK(std::abs(a/c/2.59987155-1.) < 1.e-8);
    if(temp == 5000.) CHECK(std::abs(a/c/2.03077733-1.) < 1.e-7);
    CHECK(std::abs((b/d)/(a/c)/std::exp(5.9e-15/(BOLTZMANN*temp))-1.) < 1.e-8);
#endif
    const chemistry::RateTableView view(hd_rates,temp);
    const double neutral = view.forward(35)/view.forward(38);
    const double ion = view.forward(37)/view.forward(39);
#if !CHEMISTRY_HD_GP1998
    // At the two H2 fit joins, the table interpolates across a finite
    // step. Check those interpolants independently of the point formulas.
    if(temp == 200. || temp == 1000.) {
      CHECK(std::abs(neutral/(temp == 200. ? 13.34719301 : 2.623585768)-1.) < 1.e-6);
      CHECK(std::abs(ion/(temp == 200. ? 16.52715678 : 2.738010786)-1.) < 1.e-6);
      continue;
    }
#endif
    CHECK(std::abs(neutral/(a/c)-1.) < 1.e-3);
    CHECK(std::abs(ion/(b/d)-1.) < 1.e-3);
  }
#endif
  const auto k1 = forward_rate_table[1];
  CHECK(k1(1000.) > 4.e-78 && k1(1000.) < 6.e-78);
  CHECK(std::abs(k1(15000. - 1.e-5)/k1(15000.) - 1.) < 1.e-7);
#ifdef CHEMISTRY_INVERSE_REACTIONS
  const auto &table = *env.run->rate_tables;
  for(int i = 1; i < N_T; ++i) {
    if(table.temperature[i-1] <= 500. && table.temperature[i] > 500.)
      CHECK(std::abs(table.forward[57][i] / table.forward[57][i-1] - 1.) < 0.01);
    if(table.temperature[i] > 1000. && table.temperature[i] < 1100.)
      CHECK(table.inverse[1][i] > 0. && table.inverse[1][i] < 1.e-26);
  }
#endif

  ChemWorkspace work{};
  ChemState gas{};
  CHECK(H == 0.76 && He == 0.06);
#if CHEMISTRY_H2_ROTATIONAL_GAMMA
  const double cv_rot = 1./(0.133333333333*std::tanh(4.165*(2.08661-std::log10(6100.))) + 0.533333333333);
#else
  const double cv_rot = 2.5;
#endif
  const double cv_H2 = cv_rot + std::exp(1.) / std::pow(std::expm1(1.), 2);
  for(const auto &mix : {env.composition, ChemistryComposition{0.70, 0.075, 0., 0., 0.}}) {
    const double h2 = mix.H_number_fraction / 2.;
    const double he = mix.He_number_fraction;
    gas.abund[sH2I] = h2;
    const double expected = 1. + (h2 + he) / (cv_H2 * h2 + 1.5 * he);
    CHECK(std::abs(chemistry_gamma_from_abundances(gas.abund, 6100., he) - expected) < 1.e-14);
  }
  gas.abund[sH2I] = 0.1 * H;
  gas.abund[sHII] = gas.abund[sELEC] = 1.e-4 * H;
  gas.abund[sHI] = H - 2. * gas.abund[sH2I] - gas.abund[sHII];
#ifdef CHEMISTRY_SPECIES_HELIUM
  gas.abund[sHeI] = He;
#endif
#ifdef CHEMISTRY_SPECIES_DEUTERIUM
  gas.abund[sHDI] = 1.e-6;
  gas.abund[sHI] -= gas.abund[sHDI];
  gas.abund[sDII] = 1.e-9;
  gas.abund[sELEC] += gas.abund[sDII];
  gas.abund[sDI] = env.composition.D_number_fraction - gas.abund[sHDI] - gas.abund[sDII];
#endif
  env.rho_cgs = 1.e12 * PROTONMASS;
  ChemStepData step{};
#if CHEMISTRY_CONTINUUM_COOLING_MATSUKOBA && defined(CHEMISTRY_SAHA)
  // Cold Saha trials must refresh the capture rates without a network solve.
  for(double cold : {80., 300.}) {
    work.thermodynamics.temperature = cold;
    chemistry::Driver::prepare_cell(env, gas, cold, 1., step);
    chemistry::ReactionRateEvaluator(env, gas, work).evaluate_continuum(step);
    const chemistry::RateTableView cold_rates(*env.run->rate_tables, cold);
    CHECK(work.rates.forward[2] == cold_rates.forward(2));
    CHECK(work.rates.forward[7] == cold_rates.forward(7));
#if CHEMISTRY_HELIUM_COOLING
    CHECK(work.rates.forward[4] == cold_rates.forward(4));
    CHECK(work.rates.forward[6] == cold_rates.forward(6));
#endif
  }
#endif
  const double T = 7000.;
  work.thermodynamics.temperature = T;
  chemistry::Driver::prepare_cell(env, gas, T, 1., step);
  chemistry::ReactionRateEvaluator(env, gas, work).evaluate(step);
#ifdef CHEMISTRY_INVERSE_REACTIONS
  const double n = env.rho_cgs / PROTONMASS;
  const double nc = H_criticaldensity(n*H, T, step.column_HI, gas.abund[sHI]/H, gas.abund[sELEC]/H);
  const chemistry::RateTableView rates(table, T);
  const double ratio = hydrogen::isolated_ratio(T,n,gas.abund,He);
  CHECK(std::abs(work.rates.inverse[18]/rates.inverse(18) - n*H/(nc + n*H)/(ratio*ratio)) < 1.e-12);
  CHECK(std::abs(work.rates.inverse[1]/rates.inverse(1) - ratio) < 1.e-12);
  CHECK(std::abs(work.rates.forward[57]/rates.forward(57)*ratio*ratio-1.) < 1.e-12);
#endif
  chemistry::CoolingEvaluator cooling(env, gas, work);
  work.continuum.reduction_factor = 1.;
  CHECK(cooling.radiative(step) == CHEMISTRY_STATUS_OK);
  const double comp = -5.65e-36 * std::pow(21., 4) * (T - global.cmb_temperature) *
                      gas.abund[sELEC] * 1.e12;
  CHECK(std::abs(work.diagnostics.edot_comp / comp - 1.) < 1.e-12);
#if CHEMISTRY_CONT_OPACITY
  const double thin = work.diagnostics.edot_cont;
  work.continuum.reduction_factor = 0.25;
  CHECK(cooling.radiative(step) == CHEMISTRY_STATUS_OK);
  CHECK(std::abs(work.diagnostics.edot_cont / thin - 0.25) < 1.e-12);
#endif
#ifdef CHEMISTRY_SAHA
  env.rho_cgs = 1.e20 * PROTONMASS;
  // A pre-P28 hot collapse state is far from the occupied-level solution.
  // Its tiny molecular abundance used to block a positivity-limited step.
  {
    ChemState old{};
    old.abund[sHII]=.40144*H;
    old.abund[sH2I]=7.9e-10*H;
    old.abund[sHM]=2.1e-6*H;
    old.abund[sELEC]=old.abund[sHII]-old.abund[sHM];
    old.abund[sHI]=H-old.abund[sHII]-2.*old.abund[sH2I]-old.abund[sHM];
#ifdef CHEMISTRY_SPECIES_HELIUM
    old.abund[sHeI]=He;
#endif
    env.rho_cgs=1.e22*PROTONMASS;
    work.thermodynamics.temperature=4.74e5;
    auto reference=old;
    reference.abund[sHII]=reference.abund[sELEC]=H;
    reference.abund[sHI]=reference.abund[sHM]=reference.abund[sH2I]=0.;
    CHECK(chemistry::SahaSolver{}.solve(env,old,work,1.)==CHEMISTRY_STATUS_OK);
    CHECK(chemistry::SahaSolver{}.solve(env,reference,work,1.)==CHEMISTRY_STATUS_OK);
    for(int i=0;i<N_SP;++i) CHECK(std::abs(old.abund[i]-reference.abund[i])<1.e-12);
    env.rho_cgs=1.e20*PROTONMASS;
  }
  for(int initial : {sHI,sHII,sH2I}) {
    ChemState pure{};
    pure.abund[initial] = initial==sH2I ? .5*H : H;
    if(initial==sHII) pure.abund[sELEC] = H;
#ifdef CHEMISTRY_SPECIES_HELIUM
    pure.abund[sHeI]=He;
#endif
    for(double temp : {2500., 2.e4, 2.e5}) {
      auto cell=pure;
      work.thermodynamics.temperature=temp;
      std::printf("Saha initial %d T=%g\n", initial, temp);
      CHECK(chemistry::SahaSolver{}.solve(env, cell, work, 1.) == CHEMISTRY_STATUS_OK);
      CHECK(cell.abund[sHII]>0. && cell.abund[sHI]>0.);
    }
  }
  for(double T : {2000., 5000., 15000., 1.2e5}) {
    auto cell = gas;
    work.thermodynamics.temperature = T;
    CHECK(chemistry::SahaSolver{}.solve(env, cell, work, 1.) == CHEMISTRY_STATUS_OK);
    CHECK(std::abs(cell.abund[sH2I] - gas.abund[sH2I]) > 1.e-4);
    double hydrogen = 0., charge = 0.;
    for(int i = 0; i < N_SP; ++i) {
      const auto &sp = *chemistry_species_definition(static_cast<SPECIES>(i));
      CHECK(cell.abund[i] >= 0.);
      hydrogen += sp.nuclei[CHEM_ELEMENT_H] * cell.abund[i];
      charge += sp.charge * cell.abund[i];
      if(i != sHI && i != sHII && i != sELEC && i != sH2I && i != sHM)
        CHECK(cell.abund[i] == gas.abund[i]);
    }
    CHECK(std::abs(hydrogen - H) < 1.e-13 && std::abs(charge) < 1.e-13);
    std::printf("Saha T=%g H2/H=%g e/H=%g charge=%g\n", T, cell.abund[sH2I]/H, cell.abund[sELEC]/H, charge);
#if defined(CHEMISTRY_ENERGY_IMPLICIT) && !defined(CHEMISTRY_FIXED_TEMPERATURE)
    if(T > 1.e5) {
      cell.gamma = chemistry_energy_gamma(cell.abund, T, He, env.rho_cgs);
      cell.utherm_cgs = T * BOLTZMANN / ((cell.gamma - 1.) * PROTONMASS *
                                        chemistry_molecular_weight(cell.abund, He));
      const double scale = env.rho_cgs/PROTONMASS;
      const auto direct = hydrogen::direct(T,scale*cell.abund[sHI],scale*cell.abund[sH2I],
                                          scale*He,scale*cell.abund[sELEC]+scale*cell.abund[sHM]);
      const double ionization = (table.formation_energy_kj_mol[sHII]-table.formation_energy_kj_mol[sHI])*
                                kJ_per_mol_to_eV*eV_to_erg;
      const double K = 2./direct.z*pow(2.*M_PI*ELECTRONMASS*BOLTZMANN*T/(PLANCK*PLANCK),1.5)*
                       exp(-ionization/(BOLTZMANN*T));
      CHECK(std::abs(scale*cell.abund[sHII]*cell.abund[sELEC]/(K*cell.abund[sHI])-1.) < 5.e-5);
      const double base = BOLTZMANN*T/(PROTONMASS*chemistry_molecular_weight(cell.abund,He)*
                          (chemistry_gamma_from_abundances(cell.abund,T,He)-1.));
      CHECK(std::abs((cell.utherm_cgs-base)*PROTONMASS/cell.abund[sHI]-direct.excitation)<2.e-4*eV_to_erg);
      cell.gamma=5./3.;
      CHECK(chemistry_invert_dense_energy(cell,env.rho_cgs,He));
      CHECK(std::abs(chemistry_temperature(cell.abund,cell.gamma,cell.utherm_cgs,He)/T-1.)<1.e-10);
      chemistry::Driver::prepare_cell(env, cell, T, 1.e-10, step);
      work.continuum.tau = -1.;
      work.continuum.reduction_factor = -1.;
      CHECK(chemistry::Driver{}.advance(env, 1.e-10, cell, work, 1) == CHEMISTRY_STATUS_OK);
      ChemWorkspace reference{};
      reference.thermodynamics.temperature = work.thermodynamics.temperature;
      chemistry::ReactionRateEvaluator(env, cell, reference).evaluate(step);
#if CHEMISTRY_CONT_OPACITY
      CHECK(reference.continuum.tau > 0.);
#else
      CHECK(reference.continuum.tau == 0.);
#endif
      CHECK(std::abs(work.continuum.tau - reference.continuum.tau) <=
            1.e-8 * reference.continuum.tau);
      CHECK(std::abs(work.continuum.reduction_factor /
                     reference.continuum.reduction_factor - 1.) < 1.e-8);
      std::printf("Dense hot step T=%g H+/H=%g\n", work.thermodynamics.temperature, cell.abund[sHII]/H);
      CHECK(cell.abund[sHI] > 0.);
      auto equilibrium = gas;
      CHECK(chemistry::SahaSolver{}.solve(env, equilibrium, work, 1.) == CHEMISTRY_STATUS_OK);
      CHECK(std::abs(cell.abund[sHII] - equilibrium.abund[sHII]) < 1.e-9);
    }
#endif
  }
#endif
#ifndef CHEMISTRY_FIXED_TEMPERATURE
  env.rho_cgs = PROTONMASS;
  gas.gamma = 5./3.;
  gas.utherm_cgs = 1.e6 * BOLTZMANN / ((gas.gamma - 1.) * PROTONMASS *
                                      chemistry_molecular_weight(gas.abund, He));
  const auto old = gas;
  const double dt = 1.e5;
  CHECK(chemistry::Driver{}.advance(env, dt, gas, work, 1) == CHEMISTRY_STATUS_OK);
  CHECK(gas.abund[sHII] > 0.99 * H);
  double cost = 13.598 * (gas.abund[sHII] - old.abund[sHII]) + 4.48 * old.abund[sH2I];
#ifdef CHEMISTRY_SPECIES_HELIUM
  cost += (24.587 + 54.416) * He;
#endif
  const double balance = (gas.utherm_cgs - old.utherm_cgs) * PROTONMASS / eV_to_erg +
                         cost - work.evaluation.rhoU_dot_rad * dt / eV_to_erg;
  CHECK(std::abs(balance) < 1.e-12);
  std::printf("Hot gas energy residual = %.3g eV/H\n", balance/H);
#if CHEMISTRY_CONTINUUM_COOLING_MATSUKOBA
  // Cooling is evaluated after ionization and before the single radiation step.
  const double entry_T = chemistry_temperature(gas.abund, gas.gamma,
      old.utherm_cgs - cost * eV_to_erg / PROTONMASS, He);
  double loss = continuum_cooling_rate_thin(entry_T, env.rho_cgs, gas.abund, 0, He);
#ifdef CHEMISTRY_SPECIES_HELIUM
  loss += 1.43e-27 * std::sqrt(entry_T) * gas.abund[sELEC] * 4. * He;
#endif
  CHECK(std::abs(work.evaluation.rhoU_dot_rad / loss + 1.) < 1.e-12);
#endif
#endif
  puts("PASS: primordial physics");
}
