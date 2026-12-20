#include "chemistry_model.hpp"
#include "chemistry_constants.h"
#include "cooling/H2cooling.h"
#include "cooling/cooling_func.h"
#include "thermodynamics/thermodynamics.h"
#include "species.h"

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

int main(int argc, char **argv)
{
  ChemistryConfig config{};
  chemistry_config_defaults(&config);
  config.table_root = argc > 1 ? argv[1] : "src/chemistry";
  auto created = chemistry::Model::create(config);
  if(created.status != CHEMISTRY_STATUS_OK) return 1;

  auto lte = [](double t) { return -H2_cooling_G15(1.e10, t, 0., 0.5, 0., 0., 0.); };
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

  bool ok = continuous("H2 LTE", 100., lte);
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
