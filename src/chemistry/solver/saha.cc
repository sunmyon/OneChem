#include <stdio.h>
#include <utility>
#include <string.h>
#include <math.h>

#include "chemistry_core.h"
#include "chemistry_constants.h"
#include "chemistry_tables.h"
#include "saha.h"

#include "partition.h"
#include "hydrogen_partition.hpp"

// The five-species system has one RHS. Fixed dimensions let the compiler
// unroll elimination without a LAPACK call for every equilibrium iteration.
template<int N>
static bool solve_saha_step(double (&a)[N*N], double (&b)[N])
{
  for(int k=0;k<N;++k) {
    int pivot=k;
    for(int i=k+1;i<N;++i)
      if(fabs(a[i+N*k])>fabs(a[pivot+N*k])) pivot=i;
    if(a[pivot+N*k]==0.) return false;
    if(pivot!=k) {
      for(int j=k;j<N;++j) std::swap(a[k+N*j],a[pivot+N*j]);
      std::swap(b[k],b[pivot]);
    }
    for(int i=k+1;i<N;++i) {
      const double m=a[i+N*k]/a[k+N*k];
      for(int j=k+1;j<N;++j) a[i+N*j]-=m*a[k+N*j];
      b[i]-=m*b[k];
    }
  }
  for(int i=N-1;i>=0;--i) {
    for(int j=i+1;j<N;++j) b[i]-=a[i+N*j]*b[j];
    b[i]/=a[i+N*i];
  }
  return true;
}

/******************************************/
/* ====================================== */
/*   Saha's value of atomic hydrogen      */
/*       H, H2, Hp, e, Hm                 */
/*   (RM wrote: 2018/12/10)               */
/******************************************/
double chem_saha_5sp(const ChemistryRateTables *tables, double xnH,
                     double T_K, double *abund, double neutral_helium_density,
                     double *mean_excitation_erg){
  double z_H2,z_e,z_Hp, z_Hm;
  double m_H,m_H2,m_e,m_Hp, m_Hm;

  enum { electron, atom, proton, molecule, negative, n_sp };
  constexpr SPECIES active[n_sp] = {sELEC, sHI, sHII, sH2I, sHM};
  double y[n_sp];
  for(int i = 0; i < n_sp; ++i)
    y[i] = abund[active[i]];

  // Other species remain fixed, but contribute to the two constraints.
  double available_H = 1., fixed_charge = 0.;
  for(int i = 0; i < N_SP; ++i) {
    if(i == sELEC || i == sHI || i == sHII || i == sH2I || i == sHM)
      continue;
    const auto *sp = chemistry_species_definition(static_cast<SPECIES>(i));
    available_H -= sp->nuclei[CHEM_ELEMENT_H] * abund[i];
    fixed_charge += sp->charge * abund[i];
  }

  double Z_pf[n_sp], Mass[n_sp], base[n_sp], dE[n_sp];
  double f[n_sp];
  double dy[n_sp];
  double AA[n_sp*n_sp];
  double y_H, y_H2,  y_e, y_Hp, y_Hm;
  double Ene, T_erg, err_max;

  int i, j;
  int itr;
  const int itr_max = 100;

  const double *chem_e = tables->formation_energy_kj_mol;


  T_erg = BOLTZMANN * T_K;
  Ene   = 2.*M_PI*T_erg/PLANCK/PLANCK;

  const auto thermal = hydrogen::thermal(T_K);
  const auto fixed = hydrogen::fixed(xnH, abund, neutral_helium_density);
  z_H2  = partition_H2(T_K);
  z_e   = 2.;
  z_Hp  = 1.;
  z_Hm  = 1.;

  m_H = m_Hp = m_Hm = PROTONMASS;
  m_H2  = 2.*m_H;
  m_e   = ELECTRONMASS;

  /*---------- saha equation--------------------------*/

  /* 0) H + e <-> H+ + 2e */
  dE[0]   = (chem_e[sHII]+2*chem_e[sELEC]-chem_e[sHI]-chem_e[sELEC])*kJ_per_mol_to_eV *eV_to_erg;
  Z_pf[0] = z_Hp*z_e;
  Mass[0] = m_Hp*m_e/m_H;
  base[0] = Z_pf[0] * pow(Mass[0],1.5) * pow(Ene,1.5) * exp(-dE[0]/T_erg);

  /* 1) H + H2 <-> H + H + H */
  dE[1]   = (3*chem_e[sHI]-chem_e[sHI]-chem_e[sH2I])*kJ_per_mol_to_eV *eV_to_erg;
  Z_pf[1] = 1./z_H2;
  Mass[1] = m_H*m_H/m_H2;
  base[1] = Z_pf[1] * pow(Mass[1],1.5) * pow(Ene,1.5) * exp(-dE[1]/T_erg);

  /* 2) H- + e <-> H + 2e */
  dE[2]   = (2*chem_e[sELEC] + chem_e[sHI] - chem_e[sHM] - chem_e[sELEC])*kJ_per_mol_to_eV *eV_to_erg;
  Z_pf[2] = z_e/z_Hm;
  Mass[2] = m_H*m_e/m_Hm;
  base[2] = Z_pf[2] * pow(Mass[2],1.5) * pow(Ene,1.5) * exp(-dE[2]/T_erg);

  // At a pure-species boundary the ionization row can be singular or
  // point outside the positive orthant. Seed from the H2 dissociation
  // and H ionization quadratics, then enforce charge and H conservation.
  auto equilibrium_seed = [&] {
    const auto h = hydrogen::evaluate(thermal,fixed,xnH*y[atom],xnH*y[molecule],xnH*y[proton]);
    const double kd = base[1]*h.z*h.z/xnH;
    const double ki = base[0]/(h.z*xnH);
    const double atomic = 2.*available_H*sqrt(kd)/(sqrt(kd)+sqrt(kd+8.*available_H));
    const double b = ki+fixed_charge;
    const double disc = sqrt(b*b+4.*ki*atomic);
    const double p = b>0. ? 2.*ki*atomic/(b+disc) : .5*(disc-b);
    y[proton] = p;
    y[electron] = p+fixed_charge;
    y[atom] = ki>0. ? atomic*(y[electron]/(ki+y[electron])) : atomic;
    y[molecule] = .5*(available_H-atomic);
    y[negative] = 0.;
  };
  bool seeded = y[atom]==0. || y[electron]==0. || y[proton]==0.;
  if(seeded) equilibrium_seed();

  /*---------- newton method----------------------------------------- */
  for(itr=0;itr<itr_max;itr++){
    // chemical abundance
    y_H = y[atom] ; y_H2 = y[molecule] ; y_e  = y[electron] ; y_Hp = y[proton] ; y_Hm = y[negative];

    const auto h = hydrogen::evaluate(thermal, fixed, xnH*y_H, xnH*y_H2, xnH*y_Hp);
    if(!(h.z > 0.) || !isfinite(h.z))
      return INFINITY;
    const double g[] = {base[0]/h.z, base[1]*h.z*h.z, base[2]*h.z};

    // define function of simultaneous equation (f = 0)
    /* 0) H + e <-> H+ + 2e */
    f[0] = g[0]/xnH*y_H - y_Hp*y_e;
    /* 1) H + H2 <-> H + H + H */
    f[1] = g[1]/xnH*y_H2 - y_H*y_H;
    /* 2) H- + e <-> H + 2e */
    f[2] = g[2]/xnH*y_Hm - y_H*y_e;
    /* H abundance */
    f[3] = available_H - (y_H + y_Hp + y_Hm + 2.*y_H2);
    /* charge conservation */
    f[4] = fixed_charge + y_Hp - y_e - y_Hm;

    /* calculation of Jacobian A */
    for(i=0;i<n_sp;i++)
      for(j=0;j<n_sp;j++)
	AA[i*n_sp+j] = 0.;

    AA[0+n_sp*atom] = g[0]/xnH        ; AA[0+n_sp*electron] = -y_Hp ; AA[0+n_sp*proton] = -y_e;
    AA[1+n_sp*atom] = -2.*y_H ; AA[1+n_sp*molecule]  = g[1]/xnH      ;
    AA[2+n_sp*atom] = -y_e    ; AA[2+n_sp*electron] = -y_H  ; AA[2+n_sp*negative]  = g[2]/xnH;

    AA[3+n_sp*atom] = -1. ; AA[3+n_sp*molecule] = -2. ; AA[3+n_sp*proton]  = -1. ; AA[3+n_sp*negative] = -1.;
    AA[4+n_sp*proton] = 1. ; AA[4+n_sp*negative]  = -1. ; AA[4+n_sp*electron] = -1. ;

    // Scale each mass-action residual by 1/g(T,n) before differentiating.
    // Multiply the resulting row by g for conditioning. This removes the
    // large spurious derivative of g times an off-equilibrium abundance.
    const double dlogZ[] = {0., h.d_hi, h.d_hp, h.d_h2, 0.};
    for(int col=atom; col<=molecule; ++col) {
      AA[0+n_sp*col] -= xnH*y_Hp*y_e*dlogZ[col];
      AA[1+n_sp*col] += 2.*xnH*y_H*y_H*dlogZ[col];
      AA[2+n_sp*col] += xnH*y_H*y_e*dlogZ[col];
    }

    for(i=0;i<n_sp;++i) dy[i]=-f[i];
    if(!solve_saha_step(AA,dy))
      return INFINITY;

    // Measure the full Newton correction, not the damped step.
    double alpha = 1.;
    for(i=0; i<n_sp; ++i)
      if(y[i]+dy[i]<0.)
        alpha = fmin(alpha, -.99*y[i]/dy[i]);
    // A trace species can block the whole step when the input is far
    // from LTE. Reinitialize once from mass action, keeping the same
    // conservation constraints, residual equations and convergence test.
    if(!seeded && alpha<.01) {
      equilibrium_seed();
      seeded=true;
      continue;
    }
    if(!(alpha > 0.))
      return INFINITY;
    err_max = 0.;
    for(i = 0; i < n_sp; ++i) {
      y[i] += alpha*dy[i];
      if(!isfinite(y[i]))
        return INFINITY;
      err_max = fmax(err_max, fabs(dy[i]) / fmax(fabs(y[i]), 1.e-15));
    }
    if(err_max < 1.e-10) {
      for(i = 0; i < n_sp; ++i)
        if(y[i] < 0.)
          return INFINITY;
      for(i = 0; i < n_sp; ++i)
        abund[active[i]] = y[i];
      *mean_excitation_erg = h.excitation;
      return err_max;
    }
  }
  return INFINITY;
}
