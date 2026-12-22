#include "chemistry_model.hpp"
#include "chemistry_core.h"
#include "cooling/dust_cooling.h"
#include "chemistry_constants.h"
#include "cooling/H2cooling.h"
#include "cooling/cooling_func.h"
#include "thermodynamics/thermodynamics.h"
#include "species.h"

#include <cfenv>
#include <cmath>
#include <cstdio>

template<class Function>
static bool continuous(const char *name, double t, Function evaluate)
{
  const double left = evaluate(t * (1. - 1.e-10));
  const double center = evaluate(t);
  const double right = evaluate(t * (1. + 1.e-10));
  const double tol = 1.e-8 * std::abs(center);
  if(std::isfinite(center) && center != 0. &&
     std::abs(left - center) <= tol && std::abs(right - center) <= tol)
    return true;
  std::fprintf(stderr, "%s at %.12g K: %.16g %.16g %.16g\n", name, t, left, center, right);
  return false;
}

#ifndef CHEMISTRY_FIXED_TEMPERATURE
static bool check_ionization_threshold(const chemistry::Model &model)
{
  ChemGlobalStep global{};
  global.scale_factor = 1.;
  global.cmb_temperature = 2.7255;
  ChemEnvironment env{};
  env.run = &model.run();
  env.global = &global;
  env.rho_cgs = 10. * PROTONMASS;
  env.composition = chemistry_default_composition(0.);
  const double h = env.composition.H_number_fraction;
  const double he = env.composition.He_number_fraction;
#ifdef CHEMISTRY_SPECIES_HELIUM
  const double particles = 2. * h + 3. * he;
#else
  const double particles = 2. * h + he;
#endif
  // Initially neutral gas must supply the ionization energy as well as the
  // thermal energy of the ionized particles at 1e5 K.
  double binding_eV = 13.598 * h;
#ifdef CHEMISTRY_SPECIES_HELIUM
  binding_eV += (24.587 + 54.416) * he;
#endif
  for(double factor : {0.99999, 1.00001}) {
    ChemState state{};
    state.abund[sHI] = h;
#ifdef CHEMISTRY_SPECIES_HELIUM
    state.abund[sHeI] = he;
#endif
    state.gamma = 5. / 3.;
    state.utherm_cgs = (binding_eV * eV_to_erg +
                        factor * 1.5 * BOLTZMANN * 1.e5 * particles) / PROTONMASS;
    ChemWorkspace work{};
    if(chemistry::Driver{}.advance(env, 1.e-6, state, work, 1) != CHEMISTRY_STATUS_OK)
      return false;
    const double t = chemistry_temperature(state.abund, state.gamma, state.utherm_cgs, he);
    if(factor < 1. ? !(state.abund[sHI] > 0.99*h && t > 1.e5)
                   : !(state.abund[sHII] > 0.99*h && t > 1.e5 && t < 100002.))
      return false;
  }
  return true;
}
#endif

int main(int argc, char **argv)
{
  ChemistryConfig config{};
  chemistry_config_defaults(&config);
  config.table_root = argc > 1 ? argv[1] : "src/chemistry";
  auto created = chemistry::Model::create(config);
  if(created.status != CHEMISTRY_STATUS_OK) return 1;

  auto lte = [](double t) { return -H2_cooling_G15(1.e10, t, 0., 0.5, 0., 0., 0.); };
  auto proton = [](double t) { return -H2_cooling_G15(1., t, 0., 0.001, 0., 0.998, 0.); };
  auto atomic = [](double t) { return -H2_cooling_G15(1., t, 0.998, 0.001, 0., 0., 0.); };
  auto electron = [](double t) { return -H2_cooling_G15(1., t, 0., 0.001, 0., 0., 0.1); };
  auto escape = [](double t) { return fesc_fit(t, 1.e26); };
  auto gamma = [](double t) {
    double y[TGCHEM_NUM_ABUNDANCES]{};
    y[sH2I] = 0.5;
    return chemistry_gamma_from_abundances(y, t, 0.);
  };
  auto opacity = [&](double t) {
    opacities op{};
    calc_continuum_opacities(created.model->continuum_opacity(), t, 1.e10 * PROTONMASS, 1.e14, &op);
    return op.kappa_Planck;
  };

#if CHEMISTRY_DUST_COOLING && defined(CHEMISTRY_LW_RADIATION)
  std::feclearexcept(FE_ALL_EXCEPT);
  if(dust_PEheating(0., 10., 0., 100., 1., 0) != 0. ||
     dust_PEheating(1., 10., 0., 100., 1., 0) != 0. ||
     dust_PEheating(0., 10., 1.2e-3, 100., 1., 0) != 0. ||
     !(dust_PEheating(1., 10., 1.2e-3, 100., 1., 0) > 0.) ||
     std::fetestexcept(FE_INVALID | FE_DIVBYZERO)) {
    std::fprintf(stderr, "Invalid dust photoelectric rate at zero radiation or electron abundance\n");
    return 1;
  }
#endif
  bool ok = continuous("H2-H+", 10., proton);
#ifndef CHEMISTRY_FIXED_TEMPERATURE
  if(!check_ionization_threshold(*created.model)) {
    std::fprintf(stderr, "Incorrect energy threshold for fully ionized gas\n");
    return 1;
  }
#endif
  if(dust_pe_weight(950.) != 1. || dust_pe_weight(975.) != 0.5 ||
     dust_pe_weight(1000.) != 0. || dust_pe_weight(999.99999) > 1.e-12 ||
     dust_pe_weight(950.00001) < 1. - 1.e-12) {
    std::fprintf(stderr, "Discontinuous dust photoelectric weight\n");
    return 1;
  }
  std::feclearexcept(FE_ALL_EXCEPT);
  const double cold = proton(1.);
  const double below = proton(9.);
  const double boundary = proton(10.);
  const double empty = H2_cooling_G15(1., 10., 0., 0., 0., 1., 0.);
  if(!(cold >= 0. && cold < below && below < boundary && empty == 0.) ||
     std::fetestexcept(FE_DIVBYZERO | FE_INVALID | FE_OVERFLOW)) {
    std::fprintf(stderr, "Invalid low-temperature H2 cooling or floating-point exception\n");
    return 1;
  }
  ok &= continuous("H2 LTE", 100., lte);
  ok &= continuous("H2-H", 100., atomic);
  ok &= continuous("H2-e", 100., electron);
  ok &= continuous("H2-e", 500., electron);
  ok &= continuous("gamma", 550., gamma);
  ok &= continuous("escape", 1000., escape);
  ok &= continuous("escape", 4000., escape);
  ok &= continuous("Planck opacity", std::pow(10., 4.2), opacity);
  if(!(lte(50.) > 0. && std::abs(lte(50.) / lte(100.) - std::exp(-509.85 / 100.)) < 1.e-12)) {
    std::fprintf(stderr, "Unexpected low-temperature H2 LTE rate\n");
    return 1;
  }
  return ok ? 0 : 1;
}
