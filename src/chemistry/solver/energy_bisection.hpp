#pragma once

#include <cmath>

namespace chemistry::detail {

// A failed trial supplies no sign information. Leave both outputs untouched
// on failure so the caller can recover from the last accepted state.
template<class Evaluate>
double bisect_energy(double lower, double left, double upper, double right,
                     double &temperature, double &energy, int max_iter,
                     Evaluate evaluate) {
  constexpr double failed = 1.e30;
  if(left * right > 0.)
    return failed;

  double error = 1.;
  double candidate = 0.5 * (lower + upper);
  double trial_energy = energy;
  for(int iter = 0; iter < max_iter; ++iter) {
    candidate = 0.5 * (lower + upper);
    double residual;
    if(!evaluate(candidate, trial_energy, residual) || !std::isfinite(residual))
      return failed;

    if(left * residual < 0.) {
      upper = candidate;
    } else {
      lower = candidate;
      left = residual;
    }
    error = std::abs((lower - upper) / upper);
    if(error < 1.e-5) break;
  }
  temperature = candidate;
  energy = trial_energy;
  return error;
}

} // namespace chemistry::detail
