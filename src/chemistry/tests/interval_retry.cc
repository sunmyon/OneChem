#include "interval_retry.hpp"
#include <cstdio>

#define CHECK(expr) do { if(!(expr)) { std::fprintf(stderr,"line %d: %s\n",__LINE__,#expr); return 1; } } while(0)

int main()
{
  ChemState initial{};
  initial.gamma=1.5;
  initial.utherm_cgs=10.;
  initial.abund[sHI]=1.;
  auto state=initial;
  int calls=0;
  chemistry::IntervalReport report{};
  auto fail=[&](ChemState &trial, double) {
    ++calls;
    trial.utherm_cgs=-1.;
    return CHEMISTRY_STATUS_NOT_CONVERGED;
  };
  auto status=chemistry::advance_interval(state,1.,CHEMISTRY_MAX_SUBDIVISIONS,report,fail);
  CHECK(status==CHEMISTRY_STATUS_NOT_CONVERGED);
  CHECK(calls==1+CHEMISTRY_MAX_SUBDIVISIONS && report.splits==CHEMISTRY_MAX_SUBDIVISIONS);
  CHECK(state.utherm_cgs==10.);
  calls=0;
  report={};
  auto mixed=[&](ChemState &trial, double dt) {
    ++calls;
    if(dt>.5 || (trial.utherm_cgs>=10.5 && dt>.25)) {
      trial.gamma=-1.;
      trial.abund[sHI]=0.;
      return CHEMISTRY_STATUS_NOT_CONVERGED;
    }
    trial.utherm_cgs+=dt;
    trial.abund[sHI]-=.25*dt;
    return CHEMISTRY_STATUS_OK;
  };
  status=chemistry::advance_interval(state,1.,1,report,mixed);
  CHECK(status==CHEMISTRY_STATUS_NOT_CONVERGED && calls==3);
  CHECK(state.utherm_cgs==10. && state.abund[sHI]==1. && state.gamma==1.5);
  calls=0;
  report={};
  status=chemistry::advance_interval(state,1.,2,report,mixed);
  CHECK(status==CHEMISTRY_STATUS_OK && calls==5 && report.splits==2);
  CHECK(state.utherm_cgs==11. && state.abund[sHI]==.75 && state.gamma==1.5);
  calls=0;
  report={};
  status=chemistry::advance_interval(state,1.,8,report,[&](ChemState &,double) {
    ++calls;
    return CHEMISTRY_STATUS_INTERNAL_ERROR;
  });
  CHECK(status==CHEMISTRY_STATUS_INTERNAL_ERROR && calls==1);
  std::printf("PASS: interval rollback, success and fatal errors, configured depth %d\n",
              CHEMISTRY_MAX_SUBDIVISIONS);
}
