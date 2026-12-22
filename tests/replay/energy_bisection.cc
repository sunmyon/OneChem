#include "chemistry/solver/energy_bisection.hpp"
#include <cstdio>
#include <limits>

static bool check(int fail_at, double invalid, bool trial_ok) {
  int calls = 0;
  double temperature = 11., energy = 23.;
  const auto evaluate = [&](double t, double &e, double &g) {
    e = 2. * t;
    g = ++calls == fail_at ? invalid : t - 3.;
    return calls != fail_at || trial_ok;
  };
  const double error = chemistry::detail::bisect_energy(
      1., -2., 7., 4., temperature, energy, 64, evaluate);
  if(fail_at == 0)
    return error < 1.e-5 && std::abs(temperature - 3.) < 3.e-5 && energy == 2. * temperature;
  return calls == fail_at && error >= 1.e-5 && temperature == 11. && energy == 23.;
}

int main() {
  constexpr double nan = std::numeric_limits<double>::quiet_NaN();
  constexpr double inf = std::numeric_limits<double>::infinity();
  if(!check(0, 0., true) || !check(1, nan, true) || !check(4, nan, true) ||
     !check(2, inf, true) || !check(3, -inf, true) || !check(2, 1., false)) {
    std::fprintf(stderr, "Energy bisection root or failed-trial handling is incorrect\n");
    return 1;
  }
  std::puts("PASS: bisection root, NaN, both infinities and rejected trials");
}
