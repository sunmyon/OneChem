#pragma once

namespace hydrogen {
constexpr int levels = 10;
struct Row { double v[levels]; };
struct Thermal { Row b; double isolated; };
struct Fixed {
  Row helium;
  double ions, charge; // positive ions excluding HII, in cm^-3 and e cm^-3
};
struct Result {
  double z, excitation; // mean excitation per HI in erg
  double d_hi, d_h2, d_hp; // d ln Z / d n_species, in cm^3
};

Thermal thermal(double temperature);
// Densities are scale * abundance. For Saha scale = nH, elsewhere rho/mp.
Fixed fixed(double scale, const double *abund, double neutral_helium_density);
Result evaluate(const Thermal &, const Fixed &, double hi, double h2, double hp);
Result evaluate_state(double temperature, double scale, const double *abund, double helium);
double isolated_ratio(double temperature, double scale, const double *abund, double helium);
double holtsmark(double beta);
Result direct(double temperature, double hi, double h2, double he, double effective_ions);
}
