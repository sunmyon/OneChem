#pragma once

#include "../host_options.h"

#include "species.h"
#include "include/chemistry/chemistry.h"
#include <mpi.h>
#include <cstdint>
#include <memory>
#include <vector>

namespace chemistry {
constexpr std::uint64_t arepo_ng_network_signature() {
#define CHEMISTRY_NG_NAME(symbol, ...) #symbol ";"
  constexpr char names[] = CHEM_SPECIES_LIST(CHEMISTRY_NG_NAME);
#undef CHEMISTRY_NG_NAME
  std::uint64_t hash=14695981039346656037ULL;
  for(char c:names) { hash^=static_cast<unsigned char>(c); hash*=1099511628211ULL; }
  return hash;
}
// Value storage only: safe in NG particle containers, ghost exchange and restart.
struct ArepoNgCell {
  double abundance[TGCHEM_NUM_ABUNDANCES]; // n_i / (rho / proton mass)
  double species_mass[TGCHEM_NUM_ABUNDANCES]; // gas mass times abundance
  double metallicity; // solar units
  double metal_mass; // gas mass times metallicity
#if ONECHEM_MODE != 0 && !defined(CHEMISTRY_SPECIES_HELIUM)
  double He_number_fraction; // supplied by the cell environment provider
#endif
  double gamma;
  std::uint64_t network_signature;
  void initialize(double mass, double metallicity_solar);
  double number_density(int species, double density_cgs) const; // cm^-3, chemistry proton-mass convention
  bool update_thermodynamics(double internal_energy_cgs, double density_cgs);
  double energy_at_temperature(double temperature, double density_cgs) const;
  // Sets gamma from a known temperature (O(1), no solve) and returns the matching
  // specific internal energy -- for initialization paths where the target
  // temperature is already known (e.g. InitGasTemp/MinGasTemp), so the caller isn't
  // forced to immediately invert that same energy back to a temperature via
  // update_thermodynamics(). Does not validate the result; check gamma afterwards.
  double initialize_at_temperature(double temperature, double density_cgs);
  // O(1) temperature estimate for a given specific internal energy: uses the stored
  // gamma (set by the chemistry solver, initialize_at_temperature(), or
  // update_thermodynamics()) and the real per-cell mean molecular weight -- the same
  // "gamma frozen between chemistry steps" assumption get_pressure()/
  // get_sound_speed() already rely on, not a re-solve. Returns NaN if gamma hasn't
  // been set yet.
  double temperature_at_energy(double internal_energy_cgs) const;
  void store_conserved(double mass);
  bool recover_composition(double mass);
  bool recover_conserved(double mass, double internal_energy_cgs, double density_cgs);
};

// Wire format deliberately contains no pointers, host indices or MPI handles.
struct ArepoNgWork {
  ChemistryCellEnvironment environment;
  double abundance[TGCHEM_NUM_ABUNDANCES];
  double internal_energy_cgs;
  double gamma;
  double duration_s;
  std::uint64_t id;
  ChemistryResult result;
  int status;
};

class ArepoNgAdapter final {
public:
  ArepoNgAdapter();
  ~ArepoNgAdapter();
  ArepoNgAdapter(const ArepoNgAdapter &) = delete;
  ArepoNgAdapter &operator=(const ArepoNgAdapter &) = delete;
  ChemistryStatus initialize(const ChemistryConfig &, MPI_Comm);
  // Collective on the simulation communicator, including ranks with zero work.
  // On failure, every rank retains its original work vector. MPI remains host-owned.
  ChemistryStatus advance(const ChemistryGlobalEnvironment &, std::vector<ArepoNgWork> &, bool balance);
private:
  struct Implementation;
  std::unique_ptr<Implementation> implementation_;
};
} // namespace chemistry

class BaseModule;
struct sph_particle_data;
// Optional host radiation preparation, called before MPI work redistribution.
using ArepoNgEnvironmentProvider = void (*)(const sph_particle_data *, ChemistryCellEnvironment &);
BaseModule *create_arepo_ng_chemistry_module(ArepoNgEnvironmentProvider provider = nullptr);
void chemistry_ng_initialize_particle(sph_particle_data *, bool initialize_energy);
