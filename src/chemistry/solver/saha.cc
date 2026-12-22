#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

#include "chemistry_core.h"
#include "chemistry_constants.h"
#include "chemistry_tables.h"
#include "saha.h"

#include "partition.h"

extern "C" int dgesv_(int *n, int *nrhs, double *a, int *lda, int *ipiv, double *b, int *ldb, int *info);


/******************************************/
/* ====================================== */
/*   Saha's value of atomic hydrogen      */
/*       H, H2, Hp, e, Hm                 */
/*   (RM wrote: 2018/12/10)               */
/******************************************/
double chem_saha_5sp(const ChemistryRateTables *tables, double xnH,
                     double T_K, double *abund){
  double z_H,z_H2,z_e,z_Hp, z_Hm;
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

  double Z_pf[n_sp], Mass[n_sp], g[n_sp], dE[n_sp];
  double f[n_sp];
  double dy[n_sp];
  double AA[n_sp*n_sp];
  double y_H, y_H2,  y_e, y_Hp, y_Hm;
  double Ene, T_erg, err_max;

  int i, j;
  int itr, info;
  const int itr_max = 100;
  int inc = 1;
  int ipiv[n_sp];
  const double *chem_e = tables->formation_energy_kj_mol;


  T_erg = BOLTZMANN * T_K;
  Ene   = 2.*M_PI*T_erg/PLANCK/PLANCK;

  z_H   = partition_H(T_K);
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
  Z_pf[0] = z_Hp*z_e/z_H;
  Mass[0] = m_Hp*m_e/m_H;
  g[0]    = Z_pf[0] * pow(Mass[0],1.5) * pow(Ene,1.5) * exp(-dE[0]/T_erg);

  /* 1) H + H2 <-> H + H + H */
  dE[1]   = (3*chem_e[sHI]-chem_e[sHI]-chem_e[sH2I])*kJ_per_mol_to_eV *eV_to_erg;
  Z_pf[1] = z_H*z_H/z_H2;
  Mass[1] = m_H*m_H/m_H2;
  g[1]    = Z_pf[1] * pow(Mass[1],1.5) * pow(Ene,1.5) * exp(-dE[1]/T_erg);

  /* 2) H- + e <-> H + 2e */
  dE[2]   = (2*chem_e[sELEC] + chem_e[sHI] - chem_e[sHM] - chem_e[sELEC])*kJ_per_mol_to_eV *eV_to_erg;
  Z_pf[2] = z_H*z_e/z_Hm;
  Mass[2] = m_H*m_e/m_Hm;
  g[2]    = Z_pf[2] * pow(Mass[2],1.5) * pow(Ene,1.5) * exp(-dE[2]/T_erg);

  //printf("T_gas=%g g=%g %g %g\n", T_K, g[0], g[1], g[2]);

  /*---------- newton method----------------------------------------- */
  for(itr=0;itr<itr_max;itr++){
    // chemical abundance
    y_H = y[atom] ; y_H2 = y[molecule] ; y_e  = y[electron] ; y_Hp = y[proton] ; y_Hm = y[negative];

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

    /* solve A*dy = -f with gauss elimination */
    /* use LAPACK solver                      */
    for(i=0;i<n_sp;i++)  dy[i] = -f[i];

    int lapack_size = n_sp;
    dgesv_(&lapack_size, &inc, AA, &lapack_size, ipiv, dy, &lapack_size, &info);
    if(info != 0)
      return INFINITY;

    err_max = 0.;
    for(i = 0; i < n_sp; ++i) {
      y[i] += dy[i];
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
      return err_max;
    }
  }
  return INFINITY;
}
