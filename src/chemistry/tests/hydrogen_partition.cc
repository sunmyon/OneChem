#include "hydrogen_partition.hpp"
#include "chemistry_core.h"
#include <algorithm>
#include <cmath>
#include <cstdio>

#define CHECK(e) do { if(!(e)) { std::fprintf(stderr,"failed at %d: %s\n",__LINE__,#e); return 1; } } while(0)
int main() {
  using namespace hydrogen;
  // Independent adaptive quadrature of the integrated Holtsmark PDF.
  const double refs[][2]={{.05,1.767160621351489e-5},{.1,.00014107877367754225},
    {1.,.1086077295828606},{3.,.7077478511836802},{10.,.9657648611058745},
    {31.99,.9944091571562421},{32.,.9944118148594632},{100.,.9990000930201821}};
  for(auto &p:refs) {
    std::printf("Q(%g) residual %.4g\n",p[0],holtsmark(p[0])-p[1]);
    CHECK(std::abs(holtsmark(p[0])-p[1])<1.e-10);
  }
  double a[N_SP]={};
  double zerr=0., eerr=0.;
  for(int i=0;i<201;++i) {
    const double n=pow(10.,8.+.075*i);
#ifdef CHEMISTRY_SPECIES_HELIUM
    a[sHeI]=.06;
#endif
    const auto f=fixed(n,a,.06*n);
    for(double t:{100.,2543.,9999.,10001.,15376.,42111.,2.34e5,1.2e7}) {
      const auto b=thermal(t);
      const auto r=evaluate(b,f,.31*n,.1*n,.49*n);
      const auto d=direct(t,.31*n,.1*n,.06*n,.49*n);
      CHECK(r.z>0 && r.z<=b.isolated && r.excitation>=0.);
      zerr=std::max(zerr,std::abs(r.z/d.z-1.));
      eerr=std::max(eerr,std::abs(r.excitation-d.excitation)/eV_to_erg);
    }
  }
  std::printf("max |dZ/Z| %.5g, |dE| %.5g eV\n",zerr,eerr);
  CHECK(zerr<5.e-5 && eerr<2.e-4);
  const auto b=thermal(8.e4);
  const auto f=fixed(0.,a,0.);
  CHECK(evaluate(b,f,0.,0.,0.).z==b.isolated);
  const double n=1.234e20, h=n*1.e-6;
  auto z=[&](double x,double y,double p){return log(evaluate(b,f,x,y,p).z);};
  const auto r=evaluate(b,f,n,n,n);
  CHECK(fabs((z(n+h,n,n)-z(n-h,n,n))/(2*h*r.d_hi)-1)<1.e-6);
  CHECK(fabs((z(n,n+h,n)-z(n,n-h,n))/(2*h*r.d_h2)-1)<1.e-6);
  CHECK(fabs((z(n,n,n+h)-z(n,n,n-h))/(2*h*r.d_hp)-1)<1.e-6);
  CHECK(evaluate(b,f,0.,0.,n).z < b.isolated);
  // A fixed population of doubly charged ions changes both F0 and its derivative.
  auto mixed=f;
  mixed.ions=n;
  mixed.charge=2.*n;
  const auto state=evaluate(b,mixed,n,n,n);
  const auto ref=direct(8.e4,n,n,0.,2.*n*pow(1.5,1.5));
  CHECK(std::abs(state.z/ref.z-1.)<5.e-5);
  const double plus=evaluate(b,mixed,n,n,n+h).z;
  const double minus=evaluate(b,mixed,n,n,n-h).z;
  CHECK(std::abs(log(plus/minus)/(2.*h*state.d_hp)-1.)<1.e-6);
}
