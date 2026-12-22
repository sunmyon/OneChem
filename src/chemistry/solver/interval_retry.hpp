#pragma once
#include "chemistry_core.h"

namespace chemistry {
struct IntervalReport {
  int splits = 0;
  int depth = 0;
  double duration = 0.;
};

// Only accepted intervals advance the private state. A failed second half
// discards the entire host step, including earlier successful intervals.
template<class Solve>
ChemistryStatus advance_interval(ChemState &state, double dt, int max_depth,
                                 IntervalReport &report, Solve &&solve, int depth=0)
{
  ChemState trial = state;
  report.depth = depth;
  report.duration = dt;
  auto status = solve(trial, dt);
  if(status == CHEMISTRY_STATUS_NOT_CONVERGED && depth < max_depth && dt/2. > 0.) {
    ++report.splits;
    trial = state;
    status = advance_interval(trial, dt/2., max_depth, report, solve, depth+1);
    if(status == CHEMISTRY_STATUS_OK)
      status = advance_interval(trial, dt-dt/2., max_depth, report, solve, depth+1);
  }
  if(status == CHEMISTRY_STATUS_OK) state = trial;
  return status;
}
}
