# Chemistry core

The portable implementation is C++17. CHEMISTRY_SC is no longer required;
select the module through its build source list. There is no opaque C context/workspace API
or C compatibility build mode. AREPO and standalone adapters both call native
Model, Driver and solver interfaces. C linkage remains only at actual foreign
boundaries, such as LAPACK and the older AREPO host hooks.

## Physics options and defaults

`/Users/j/Desktop/codex/1ZONE/src/chemistry/chemistry_build_config.h` is the single
source of portable physics defaults. Every physics switch below takes numeric
`0` (disabled) or `1` (enabled); compiler `-DNAME` means `1`. Headers supplied by
hosts must write `#define NAME 1`, not an empty definition, for canonical options.
Unlike the species presence flags, `=0` really disables these physics switches.
Set only overrides, for example:

```sh
make -C /Users/j/Desktop/codex/1ZONE BUILDDIR=build-custom EXEC=1ZONE_custom EXTRA_OPT='-DCHEMISTRY_THREE_BODY_ABEL02 -DCHEMISTRY_H2_COOLING_GP12 -DCHEMISTRY_DUST_COOLING=0'
```

| Option (all prefixed `CHEMISTRY_`) | Default |
| --- | --- |
| `THREE_BODY` | 1 |
| `H2_FORMATION_ON_DUST` | DUST_COOLING |
| `CASE_B` | 1 |
| `MARTIN97` | 1 |
| `THREE_BODY_ABEL02` | 0 |
| `THREE_BODY_FLOW07` | 0 |
| `THREE_BODY_FORR13` | 1 unless another three-body prescription is selected |
| `ENZO` | 0 |
| `O05` | HIRANO |
| `HIRANO` | 0 |
| `HD_GP1998` | 0 (GA08 forward rates with ARCHE detailed balance) |
| `DUST_COOLING` | 1 when CHEMISTRY_METALLICITY is defined, otherwise 0 |
| `MOLECULAR_LINE_COOLING` | 1 with carbon/oxygen species, otherwise 0 |
| `METAL_LINE_COOLING_SD93` | 0 |
| `HELIUM_EQ_COOLING` | 0 |
| `HELIUM_COOLING` | 1 with helium species, otherwise 0 |
| `HLINE_COOLING_THIN` | 0 |
| `CONTINUUM_COOLING_MATSUKOBA` | 1 |
| `CONT_OPACITY` | 1 |
| `H2_OPACITY` | 1 |
| `H2_OPACITY_FIT` | H2_OPACITY |
| `H2_COOLING_G15` | 1 unless another H2 cooling prescription is selected |
| `H2_COOLING_GP12` | 0 |
| `H2_PARTITION_EBM1989` | 0 |
| `H2_PARTITION_I87` | 0 |
| `H2_PARTITION_R85` | 0 |

With deuterium enabled, reactions 35 and 37 use Glover & Abel (2008)
reactions 37 and 39. Reactions 38 and 39 use the forward rates divided
by their equilibrium constants. The model tabulates all four rates at
initialization, independently of `CHEMISTRY_INVERSE_REACTIONS`. The ARCHE
primordial prescription uses the spin-normalized HD partition table
(2–6000 K, endpoints held outside the table), the equilibrium H2 fit
with a BFM cap, and energy releases of 5.72e-14 and 6.31e-14 erg.
The H2 fit switches at 200 and 1000 K. OneChem interpolates each rate
across those joins. Below 1 K the ion forward rate is held at its 1 K
value because the polynomial extrapolates to negative values on the grid.

Set `CHEMISTRY_HD_GP1998=1` in the standalone make invocation or define
the same macro in the host build to restore the previous four coefficients,
including the HIRANO variant of reaction 37. The switch leaves the species
list, HD line cooling and CMB heating unchanged.

With no partition option selected, use the EBM1989 partition function fitted by
Matsukoba, preserving the previous default (distinct from `H2_PARTITION_EBM1989`).
Conflicting model selections and invalid dependencies fail at compilation.
H2 formation on dust defaults off when dust cooling is explicitly disabled;
requesting it with dust cooling disabled is an error. Explicit helium cooling
settings override its species-dependent default. HIRANO implies O05; ENZO and
O05/HIRANO are incompatible. The Matsukoba switch also selects some reaction
rate fits, as in the existing implementation.

### Dense hydrogen (P28)

The hydrogen partition sum uses levels 1 through 10 at all temperatures.
Independent 4096-interval log grids tabulate the Boltzmann weights (1000 to
1e7 K) and occupation probabilities (1e8 to 1e24 per cubic centimetre).
The density grids extend linearly to unit occupation at zero density.
The other out-of-range values are evaluated from the model directly.
The immutable grids are shared across cells.

The neutral hard-sphere radii are 1.5 j² Bohr radii for HI, 1.45 Angstrom for
H2 and 0.50 Angstrom for HeI. The last two are fixed choices from Mihalas,
Dappen & Hummer (1988), discussed by Rohrmann et al. (2002), MNRAS 335, 499.
Positive ion microfields use the Holtsmark CDF and the mean-charge prescription
of [Hummer & Mihalas (1988), equations 4.24–4.35](https://articles.adsabs.harvard.edu/pdf/1988ApJ...331..794H).
The five-species solve holds the other species fixed. Electrons enter the
charge equation but are excluded from the quasistatic ion field.
This approximation omits screening, ion correlations and nonideal
free-energy derivatives.

The Saha Newton iteration updates both the occupations and their derivatives.
Network rates derived by detailed balance include the corresponding powers of
the occupied-to-isolated partition ratio at rate evaluation time. The
fixed-rate chemical solve keeps those coefficients fixed for each solve.

With CHEMISTRY_SAHA enabled above rho/mp = 1e18 cm^-3, specific thermal energy
includes the mean excitation energy times the number of neutral H atoms per
gram. Low-density nonequilibrium gas retains the original thermal energy
definition. The energy residual counts excitation once. The stored gamma
represents 1 + P/(rho u), not an adiabatic derivative. When setting an initial
temperature use chemistry_energy_gamma with the physical density in cgs.
The AREPO-NG temperature, energy and conserved-state conversion methods now
require that density argument. Old dense snapshots omit this excitation
energy, so the temperatures inferred from a given stored energy can change.

Run `make check-hydrogen-partition check-primordial-physics` for direct sums,
microfield reference values, Jacobian derivatives, Saha and thermal checks.

Old presence-only physics names are accepted at the central compatibility
boundary and mean enabled, including empty historical header definitions.
When both spellings occur, the canonical option wins. Use canonical `=0` to
disable an option. The Config.sh importer translates old names to canonical
names and preserves explicit values. Old reaction-table requirement names
remain readable. The archived implementation keeps its historical build flags.
The old `MOLECULAR_LINE_COOLING` Make variable is an input alias for
`CHEMISTRY_MOLECULAR_LINE_COOLING`; both `0` and `1` are supported.

## Execution flow

```mermaid
flowchart TD
  Host[Host: units and active cells] --> Driver[Driver::advance: validate and import]
  Driver --> Step[Prepare shielding and subcycle]
  Step --> Select[Select solvers]
  Select --> Energy[EnergySolver]
  Select --> Explicit[ExplicitSolver]
  Select --> Saha[SahaSolver]
  Select --> Fixed[FixedRateSolver]
  Energy --> Fixed
  Fixed --> Problem[FixedRateProblem: frozen initial state and rates]
  Problem --> Newton[NewtonSession: mutable iteration]
  Newton --> Constraints[ConservationSystem: projection and Jacobian reduction]
  Newton --> Linear[LAPACK linear solve]
  Newton --> Result[Accepted candidate]
  Energy --> Result
  Explicit --> Result
  Saha --> Result
  Result --> Export[Driver exports state on success]
```

Read these files in order:

1. `/Users/j/Desktop/codex/1ZONE/src/chemistry/chemistry_core.h` and
   `/Users/j/Desktop/codex/1ZONE/src/chemistry/chemistry_driver.cc`: Driver input
   conversion, validation, step preparation, subcycling and successful-state export.
2. `/Users/j/Desktop/codex/1ZONE/src/chemistry/solver/chemistry_solver.h` and
   `/Users/j/Desktop/codex/1ZONE/src/chemistry/solver/chemistry_solver.cc`:
   EnergySolver, ExplicitSolver, SahaSolver and shared chemistry constraints.
3. `/Users/j/Desktop/codex/1ZONE/src/chemistry/solver/fixed_rate_solver.hpp` and
   `/Users/j/Desktop/codex/1ZONE/src/chemistry/solver/fixed_rate_solver.cc`:
   immutable FixedRateProblem, per-call NewtonSession, options and scratch.
4. `/Users/j/Desktop/codex/1ZONE/src/chemistry/solver/linear_algebra.hpp` and
   `/Users/j/Desktop/codex/1ZONE/src/chemistry/solver/linear_algebra.cc`:
   matrix assembly/factorization backend.

## Ownership and solver contracts

Model owns reaction topology, generated reaction-rate tables, molecular cooling,
dust opacity and continuum/SD93 tables. Factories return ResourceOwner handles;
partial loader failures unwind through destructors. Variable-size reaction
storage uses std::vector; table/index arrays use unique_ptr<T[]> with nothrow
allocation. No core-owned allocation requires a manual free call. Model exposes const borrowed
views whose lifetime ends with Model. The declarations and construction are in
`/Users/j/Desktop/codex/1ZONE/src/chemistry/chemistry_model.hpp` and
`/Users/j/Desktop/codex/1ZONE/src/chemistry/chemistry_model.cc`.

Driver and solvers do not own Model or each other. Every concurrent call needs
its own ChemWorkspace and NewtonScratch. Enabled profiling counters, residual
traces and failure codes are thread-local. Reports describe only the calling
thread; hosts may serialize report output to keep log records together.

All native solver entry points return ChemistryStatus: OK means success;
NOT_CONVERGED, INVALID_ARGUMENT and INCOMPATIBLE_STATE are distinct failures.
The frozen initial state is restored when a fixed-rate solve fails. Driver's
host-value overload commits the caller's abundances/energy only on success.
The low-level internal-state overload is not transactional.

ConservationSystem (also named ChemConservationSystem) owns the selected
reservoirs, elemental/charge totals and inverse dependent matrix. Its methods
build a chart, project abundances, reconstruct algebraic species and reduce a
Jacobian. Constraint storage is private, with read-only accessors for numerical
control. ChemNewtonSystem prepares/initializes its iterate, builds the Jacobian,
updates timescales and exports a converged solution. FixedRateProblem owns an immutable seed/reference; NewtonSession uses
its own chart copy so reservoir reselection does not mutate the problem.
The shared declaration is in
`/Users/j/Desktop/codex/1ZONE/src/chemistry/solver/chemistry_newton_internal.h`.

EnergySolver's private EnergyInput groups environment, prepared step, chemistry
solver selection and duration. ResidualMode distinguishes trial evaluation from
commit and commit-with-report. Continuation points hold local candidate states
and workspaces. ExplicitSolver supports the selected sequential/simultaneous
update; SahaSolver is compiled only when CHEMISTRY_SAHA is enabled.

## Rates, cooling and tables

ReactionRateEvaluator and CoolingEvaluator borrow environment, state and
workspace; they allocate no run resources. Their implementations are in
`/Users/j/Desktop/codex/1ZONE/src/chemistry/reaction_network/reaction_rates.cc` and
`/Users/j/Desktop/codex/1ZONE/src/chemistry/cooling/chemistry_cooling.cc`.
LogGridView and RateTableView provide temperature lookup without owning tables.

ChemReactionNetwork exposes its native members directly; no network forwarding
functions remain. ReactionRateEvaluator returns void because it has no failure
path; solvers and cooling retain their explicit status contracts.

Resource implementations remain beside their data: reaction topology in
`/Users/j/Desktop/codex/1ZONE/src/chemistry/reaction_network/reaction_network.cc`,
molecular tables in
`/Users/j/Desktop/codex/1ZONE/src/chemistry/cooling/molecular_cooling.cc`, dust in
`/Users/j/Desktop/codex/1ZONE/src/chemistry/cooling/dust_cooling.cc`, and continuum
plus optional SD93 tables in
`/Users/j/Desktop/codex/1ZONE/src/chemistry/cooling/cooling_func.cc`.
Species metadata/normalization remain in
`/Users/j/Desktop/codex/1ZONE/src/chemistry/species.cc`.

Config.table_root names the directory containing the tables subdirectory.
Initialization loads all required data; evaluation performs no lazy file I/O.
Feature selection and species layout remain compile-time choices, which must
match between the host and core.

### Low-temperature continuum emission

With `CHEMISTRY_CONTINUUM_COOLING_MATSUKOBA`, the optically thin coefficients
follow [Matsukoba et al., Appendix A](https://arxiv.org/pdf/1901.00007#page=12)
in their fit range (500 to 20000 K, starting at 900 K for H-minus free-free).
The previous high-temperature extrapolation is unchanged.

At and below 100 K the H and H-minus photon energies include the binding
energies credited by the chemical update (13.598 and 0.78 eV in this network).
They multiply the forward radiative capture rates, so nonradiative changes in
abundance do not generate recombination photons. H uses the ratio of cooling
to recombination coefficients from [Hui & Gnedin, Appendix A](https://arxiv.org/pdf/astro-ph/9612232#page=28)
for the electron kinetic energy. H-minus uses the Maxwellian capture-weighted
mean derived from the temperature dependence of reaction 7. The chemical
update omits helium binding energy, so He cooling includes only thermal losses.
He II uses $k_B T$ per recombination, an extrapolation at these temperatures.
He III uses hydrogenic scaling. The continuum escape factor still applies.

Between 100 and 500 K a cubic weight in log temperature joins the capture
model to the existing coefficients. This preserves the calibrated fits but
does not enforce cancellation of binding energy in the transition or above.
For example at 200 K the Case B H continuum carries about 74% of the binding
energy credited by recombination. Below their fit ranges H free-free uses a
constant Gaunt factor and H-minus free-free and both collision-induced
emission terms use power laws matched to the boundary value and log slope.
These are low-temperature approximations. The raw collision-induced emission
polynomials rise rapidly as temperature decreases below their minima.

## Host integration and verification

The native calling contract is documented in
`/Users/j/Desktop/codex/1ZONE/src/chemistry/docs/PUBLIC_API.md`; ownership lifetimes
in `/Users/j/Desktop/codex/1ZONE/src/chemistry/docs/CONTEXT_LIFETIMES.md`; AREPO's
single adapter in `/Users/j/Desktop/codex/1ZONE/src/chemistry/docs/AREPO_ADAPTER.md`.
ARCHE/AREPO2 integration is future work and has not been validated here.

From `/Users/j/Desktop/codex/1ZONE`, verification targets include
check-chemistry-cpp, check-chemistry-model, check-chemistry-fixed-rate,
check-chemistry-initialization and check-energy-replay. Module boundary tests run
from `/Users/j/Desktop/codex/1ZONE/src/chemistry` with target check.

The initialization regression covers exact-zero and sub-floor species. Export
floors are heuristic, not physical source terms: if a floored candidate violates
conservation, export uses the converged unfloored state after checking the same
algebraic constraints. In particular, floors cannot create metals at zero
metallicity. Replays separately verify captured energy-integration cases.

The standalone host owns ChemistryStandaloneAdapter instances. Configuration,
units and prepared-step state are per instance; a new configuration invalidates
the previous step. The host value structures and status mapping are preserved.
All production units under the chemistry, standalone and radiation source trees
are now C++17. C test clients and radiation/older-host foreign linkage remain
intentional. Historical implementations under legacy are outside this migration.

When updating from the C source layout, use a fresh build directory or clean
the previous build: generated dependency files can still name removed .c files.

## Build options

ExplicitSolver uses the same initial state for all species and solves one
coupled linear system. The only supported CHEMISTRY_EXPLICIT_UPDATE setting
is SIMULTANEOUS. The old SEQUENTIAL setting and its preprocessor aliases
are rejected because they gave inconsistent reaction extents for HD exchange.

### Failed chemistry steps

By default CHEMISTRY_MAX_SUBDIVISIONS=0. A failed integration returns its
status with the original cell state intact. The standalone run and AREPO
stop on failure. In distributed AREPO the owner receives the status in the
normal exchange before writing particle data. The diagnostic survey still
stops each failing trajectory and proceeds to the next survey case.

For production runs, set `CHEMISTRY_MAX_SUBDIVISIONS=8` when building
the standalone executable or in the host build configuration. Values 1–8
allow that many levels of bisection only after NOT_CONVERGED. At depth 8
the shortest attempted interval is 1/256 of the host step. The chemistry
driver retries the failed interval from its initial state and updates the
second half from the first accepted half. It holds the external environment
fixed, recomputes cell data for each interval, and commits only after covering
the full duration. The returned energy change spans the full step. Cooling
times and dust diagnostics describe the last accepted interval. Internal
errors and invalid inputs do not trigger bisection. This setting does not
disable the solver's ordinary timestep selection or nonlinear iterations.

CHEMISTRY_SUBDIVIDED records successful recoveries. CHEMISTRY_STEP_FAILURE
reports the final status, attempted interval and depth. The accompanying
CHEMISTRY_RERUN_V1 line records the original integration input. The public
API returns a status so host applications can handle termination safely.

| Canonical name | Accepted older spelling | Meaning |
|---|---|---|
| CHEMISTRY_ENERGY_BRACKET_FALLBACK | FLAG_BRENT | Enable the bracketed energy-root fallback |
| CHEMISTRY_SAHA_DIAGNOSTICS | CHEM_SAHA_DIAGNOSTICS | Record Saha chemical heating diagnostics |
| STANDALONE_EXTERNAL_RADIATION | CHEM_REPLAY_EXTERNAL_RADIATION | Standalone radiation rates are supplied externally, including non-replay runs |

Species and reaction/cooling model options use CHEMISTRY_ names. Some solver
and host radiation options retain their existing names. Aliases are resolved in the chemistry build configuration
or standalone compatibility header. Legacy implementations retain their own
option spelling. Unused SINK, SPLIT, CMB_HEAT_PROPER and VARIABLE_GAMMA definitions
have been removed from the root build.

The AREPO configuration importer scans C and C++ implementation/header files,
excludes test fixtures, and recognizes both defined(...) and numeric #if options.
Run check-build-options from /Users/j/Desktop/codex/1ZONE to validate the mapping.

Historical binaries, comparison results and legacy implementations are retained
as reference material; they are not linked into the current portable build.

## Species options

| Canonical option | Historical spelling |
|---|---|
| CHEMISTRY_SPECIES_HELIUM | HELIUM |
| CHEMISTRY_SPECIES_DEUTERIUM | HD |
| CHEMISTRY_SPECIES_H2_PLUS | H2_PLUS |
| CHEMISTRY_SPECIES_HD_PLUS | HD_PLUS |
| CHEMISTRY_SPECIES_D_MINUS | DMINUS, HD_MINUS |
| CHEMISTRY_SPECIES_CARBON_OXYGEN | CARBON_OXYGEN_CHEMISTRY |
| CHEMISTRY_SPECIES_CARBON_OXYGEN_HIGH_IONIZATION | CARBON_OXYGEN_HIGH_IONIZATION |

DEUTERIUM enables D, D+ and HD; it does not select only the HD molecule. HD_PLUS
and D_MINUS require DEUTERIUM. Carbon/oxygen high ionization requires the
carbon/oxygen network, which requires CHEMISTRY_METALLICITY. These are presence-based
compiler options: omit an option to disable it, rather than defining it as 0.

Implementation conditionals and reaction-table requirements use canonical names.
The build configuration translates historical compiler spellings in one place;
HD_MINUS was a diagnostic typo referring to D-, not a separate HD- species.
Older reaction tables remain loadable, and the AREPO Config.sh importer emits
canonical names. Reaction species labels and diagnostic output labels are unchanged.

The root Make variable is now CHEMISTRY_SPECIES_CARBON_OXYGEN=0/1 (default 1);
CARBON_OXYGEN_CHEMISTRY=0/1 is retained as an input alias. Other species options
can be supplied through EXTRA_OPT. Archived implementations retain their old
spellings, with the root build translating canonical flags for that branch.

Detailed solver/cooling diagnostics are compiled with `CHEMISTRY_DEBUG=1`
(default: `0`). Output still requires the per-cell/workspace runtime flag
`diagnostics_enabled`; this is not a particle-ID selector. Normal failure
diagnostics remain available without a debug build.

`CHEMISTRY_UPDATE_CORE_LENGTH` is a numeric solver option, default `1`. It recomputes
core length from density and the current trial temperature; `=0` uses the
host-supplied length. The optional Make variable `CHEMISTRY_UPDATE_CORE_LENGTH=0/1` overrides it.
`CHEMISTRY_H2_ROTATIONAL_GAMMA` defaults to `1` and accounts for the low-temperature
H2 rotational transition in the heat capacity. `=0` selects the former alternative;
`GAMMA_NEW` remains an accepted presence-only input alias.
Metal physics is enabled by `CHEMISTRY_METALLICITY`. Hosts that historically
spell it `METALLICITY` (old AREPO, standalone) keep that spelling; it is mapped to
`CHEMISTRY_METALLICITY` at the build-config boundary. Dust cooling defaults on only
when `CHEMISTRY_METALLICITY` is defined. Explicit dust settings still override this
default. Carbon/oxygen chemistry requires `CHEMISTRY_METALLICITY`; it does not
invent a metallicity value. In standalone, the value comes from
`METALLICITY=<log10 Z/Zsun>` (`METALLICITY=0` means solar metallicity, not disabled
metal physics), so standalone must set `METALLICITY` rather than
`CHEMISTRY_METALLICITY`.

## Cell composition

`ChemistryCellEnvironment::metallicity` is the dust and opacity metallicity
in solar units. All abundances in `composition` and `ChemistryState` are
particle counts divided by rho/mp.

The host selects storage with `ONECHEM_ADAPTOR` (AREPO = 1 including
GFM, AREPO2 = 2) and input with `ONECHEM_MODE` (DEFAULT or FIXED = 0, ELEMENTS = 1,
SPECIES = 2). The native AREPO2 executable uses its own adapter. The
AREPO host uses the same adapter with or without GFM. With GFM stellar
evolution, omitting the mode selects ELEMENTS or SPECIES if the C/O network
is enabled. Explicit DEFAULT retains fixed chemistry budgets for comparison.
Other hosts retain DEFAULT when the mode is omitted.
The adapter enables metal cooling for ELEMENTS and the C/O network for
SPECIES. Only the public input and output carry the composition selection.
Each `ChemEnvironment` carries its own `composition` with `H_number_fraction`,
`He_number_fraction`, `D_number_fraction`, `C_number_fraction` and
`O_number_fraction`. All five count nuclei per rho/mp. Normalize to H only
inside calculations that use n_i/n_H. The solver receives these values,
including for new Newton guesses. The direct driver overload requires an
already prepared environment and charge-balanced state.

* `CHEMISTRY_COMPOSITION_DEFAULT` (zero) retains the legacy fixed H/He/D
  budgets and metallicity prescription. `chemistry_default_composition(Z)`
  returns the reference network mixture for Z in solar units. The trace
  cooling configuration keeps its original C/H and O/H coefficients.
  The optional
  `CHEMISTRY_NORMALIZE_ABUNDANCES` solar rescaling applies only here.
* `CHEMISTRY_COMPOSITION_ELEMENTS` takes `composition` from the host.
  Set H, He, D, C and O to the respective mass fractions divided by
  1, 4, 2, 12 and 16.
  H, He and D retain their input species ratios within each family, with
  hydrogen in HD accounted for first. Supply a partition for each active
  family with nonzero total. Zero C or O is a physical zero at any Z.
  With `CHEMISTRY_METALLICITY` and no C/O network, all C and O are
  trace CII and OI coolants. They supply no electrons to the H network.
  Set SD93 off for CII and OI alone. Explicitly enabling SD93 retains
  the original additional cooling. Dust processes still use total Z.
* `CHEMISTRY_COMPOSITION_SPECIES` uses the stored species to infer element
  budgets before integration. The C/O network uses this mode for individual
  abundances, including mixed molecules. CH is an input in the full network
  and an internal variable with `CHEMISTRY_INTERMEDIATE_EQUILIBRIUM`.
  The network evolves the supplied partition. Electrons follow ionic charge.

In AREPO with GFM stellar evolution the gas state contains ELEC, HI, HII,
HeI, HeII, HeIII, H2I and HM, with optional network extensions. Give fresh
gas a species partition via ChemicalAbundances or the INITUNIFORM parameters.
GFM scales the initial parameter ratios to the cell's H and He budgets.
A supplied species state sets those budgets directly. For variable composition,
GFM derives H and He for stellar evolution from the transported species and
reconstructs electrons from charge. At a face, AREPO scales the species
and metal fluxes together by the mass flux divided by the sum of H, He
and metal mass fractions. H2 counts twice, He nuclei count four times
and electrons do not enter the sum. The metal contribution is the sum
of the metal slots including OtherMetals when present, or total Z otherwise.
The limiter switches the entire mixture to donor values when necessary.
Thermal wind and stellar returns enter
as HII and HeIII. When the D network is enabled, the AREPO host requires
a Deuterium entry in GFM in every mode and fails at startup if absent.
ELEMENTS uses GFM C and O mass fractions on AREPO or a
cell environment provider on AREPO2. SPECIES requires the host to supply new C and O in
the species array.
`CHEMISTRY_SPECIES_HELIUM` evolves HeI, HeII and HeIII with the supplied
radiation. Without it, `CHEMISTRY_HELIUM_EQ_COOLING` optionally estimates
He stages in collisional equilibrium for excitation cooling. It does not
solve photoionization equilibrium or add electrons to the evolved network.

On success, read the evolved species, specific thermal energy and gamma from
`ChemistryState`. `ChemistryResult::composition_mode` records the selected
input and `ChemistryResult::composition` reports final nuclear abundances in
the same units as the input. The output counts each nucleus in the solved
species, including algebraic intermediates. Untracked reservoirs retain their
prescribed totals. No CI, CII or molecular output is generated from elemental
input. AREPO updates its species and mass-weighted species arrays and keeps
GFM element masses under the control of advection and stellar enrichment.

AREPO background radiation takes its blackbody effective temperature directly
from `All.Teff` (kelvin), at initialization and each step. TYPE_B/TYPE_3E4 do
not select the AREPO spectrum; the host must supply a valid temperature.

## Initialization report

After successful `Model::create`, a human-readable report lists resolved species,
reaction prescriptions, cooling/opacity, thermodynamics, solver policy and
diagnostics. It reports model names and on/off states rather than macro names.
The solver section describes the default driver policy, not a fixed solver for
every cell: runtime solver overrides and the high-density Saha switch can change
which solver is executed. Radiation temperatures and cell metallicities are host
runtime inputs, not fixed properties of Model initialization.

`ChemistryConfig::print_configuration` defaults to 1; set it to 0 for silent
construction. AREPO enables it only on rank 0. Failed construction prints no
configuration report. ChemistryConfig's ABI version is 2 after adding this field.

The report also includes radiation/shielding couplings, conservation constraints,
Newton residual threshold, Saha threshold, Jeans temperature limit, table root
and the configured timestep safety factor. Metallicity is labeled as host input;
a per-cell value or runtime radiation temperature is not invented at Model creation.

Chemistry-owned solver, reaction and thermodynamic settings now use CHEMISTRY_
names; old compiler names remain input aliases at the build-config boundary.
Make controls likewise accept their former names as aliases. Host options such
as METALLICITY (mapped to CHEMISTRY_METALLICITY), LW_RADIATION_LOCAL, IONIZING_PHOTON, RYTR_*, METAL_ADVECTION_SC,
CONSTANT_METALLICITY, CHEM_BALANCE and refinement settings keep their names.

### Chemistry option renames

| Previous input spelling | Canonical spelling |
|---|---|
| `CHEM_DIFF_ANALYTIC` | `CHEMISTRY_DIFF_ANALYTIC` |
| `CHEM_DIFF_NUMERICAL` | `CHEMISTRY_DIFF_NUMERICAL` |
| `CHEM_DISABLE_CARBON_OXYGEN_CONSERVATION` | `CHEMISTRY_DISABLE_CARBON_OXYGEN_CONSERVATION` |
| `CHEM_ENERGY_BRACKET_FALLBACK` | `CHEMISTRY_ENERGY_BRACKET_FALLBACK` |
| `CHEM_EQUILIBRIUM_SPECIES_CONVERGENCE` | `CHEMISTRY_EQUILIBRIUM_SPECIES_CONVERGENCE` |
| `CHEM_EXPLICIT_SIMULTANEOUS` | `CHEMISTRY_EXPLICIT_SIMULTANEOUS` |
| `CHEM_FULL_IMPLICIT_EQUILIBRIUM_INITIALIZATION` | `CHEMISTRY_FULL_IMPLICIT_EQUILIBRIUM_INITIALIZATION` |
| `CHEM_INTERMEDIATE_EQUILIBRIUM` | `CHEMISTRY_INTERMEDIATE_EQUILIBRIUM` |
| `CHEM_NEWTON_LU_REUSE` | `CHEMISTRY_NEWTON_LU_REUSE` |
| `CHEM_NEWTON_RESIDUAL_GATE_LIMIT` | `CHEMISTRY_NEWTON_RESIDUAL_GATE_LIMIT` |
| `CHEM_SAHA_DIAGNOSTICS` | `CHEMISTRY_SAHA_DIAGNOSTICS` |
| `CHEM_CO_O2_DEPENDENT_DENSITY` | `CHEMISTRY_CO_O2_DEPENDENT_DENSITY` |
| `ENERGY_IMPLICIT` | `CHEMISTRY_ENERGY_IMPLICIT` |
| `HYBRID_IMPLICIT` | `CHEMISTRY_HYBRID_IMPLICIT` |
| `SAHA` | `CHEMISTRY_SAHA` |
| `INVERSE_REACTIONS` | `CHEMISTRY_INVERSE_REACTIONS` |
| `CMB_HEATING` | `CHEMISTRY_CMB_HEATING` |
| `UPDATE_L_CORE_IN_SOLVER` | `CHEMISTRY_UPDATE_CORE_LENGTH` |
| `JEANS_LENGTH_TMAX` | `CHEMISTRY_JEANS_TEMPERATURE_MAX` |
| `MAX_ITER_CHEM` | `CHEMISTRY_MAX_ITERATIONS` |
| `FIX_TEMPERATURE` | `CHEMISTRY_FIXED_TEMPERATURE` |
| `SET_TMAX` | `CHEMISTRY_TEMPERATURE_MAX` |

## TODO: X-ray radiation

- [ ] Implement a host-independent X-ray radiation evaluator for primary H/He
  photoionization and heating, with an explicit spectrum, intensity, units and
  absorbing column inputs.
- [ ] Add secondary ionization and heating with explicit electron-fraction
  dependence; define how primary and secondary contributions are combined.
- [ ] Feed evaluated rates through the existing chemistry radiation inputs;
  extend the input contract only where necessary, without host globals in core.
- [ ] Validate zero intensity, optically thin/attenuated limits, energy deposition
  and primary/secondary rates against documented reference cases before exposing
  a supported option.

The unsupported standalone `X_RAY` / `X_RAY_2nd` branches and declarations were
removed. Their former option names are not supported settings. Archived legacy
sources are retained as historical reference, not a validated implementation.

Radiation settings use CHEMISTRY_LW_RADIATION,
CHEMISTRY_BACKGROUND_LW_RADIATION and CHEMISTRY_LW_SELF_SHIELDING.
Photoionization uses the AREPO spelling IONIZING_PHOTON. LW_RADIATION_LOCAL
and RYTR_* remain unchanged host settings. Historical names are accepted at
the configuration and reaction-table input boundaries. These switches remain
presence-based: omit them to disable, rather than defining them as zero.

## AREPO2 NG adapter

The NG bridge is kept in three files under
`/Users/j/Desktop/codex/1ZONE/src/chemistry/adapters/arepo_ng`:

- `/Users/j/Desktop/codex/1ZONE/src/chemistry/adapters/arepo_ng/chemistry_arepo_ng.h`: value-only particle storage (`ArepoNgCell`), pointer-free work packets, and the adapter interface.
- `/Users/j/Desktop/codex/1ZONE/src/chemistry/adapters/arepo_ng/chemistry_arepo_ng.cc`: composition/energy conversion, shared Model lifetime, per-rank workspace, local execution and bounded MPI work distribution.
- `/Users/j/Desktop/codex/1ZONE/src/chemistry/adapters/arepo_ng/chemistry_arepo_ng_module.cc`: NG lifecycle, parameters, unit conversion, active-cell gathering, snapshots and result application.

NG is built against the same source tree using `CHEMISTRY_ROOT`; no copied solver,
C API or intermediate forwarding wrapper is required. Its particle contains
abundances, mass-weighted species amounts, metallicity, mass-weighted metallicity,
gamma and a species-network signature. Domain and binary restart storage retain
these values. Ghost primitive refresh and flux packets explicitly carry the new
fields. Refinement transfers species amounts with the existing mass/volume
weights; NG's pre-existing unsupported remote derefinement path remains unsupported.

Hydro transports composition with **first-order upwind** fluxes. Each primitive
update recovers abundances from conserved amounts and solves the existing
chemistry gamma(T) relation for the current internal energy. Pressure, sound speed,
pressure prediction and HLLD energy evaluation use the cell gamma. HLLD uses a
**frozen composition-dependent gamma** in each Riemann problem; this does not
implement a general thermodynamic EOS Riemann solver. Initial temperature and
minimum temperature are converted per cell with that same composition model.

The chemistry sweep uses the actual NG `TimeBin`, not the hydro stability limit
`TimeBinHydro`. This matters for gravity-limited cells and extended restart timelines.
`ChemistryBalanceWork=1` distributes pointer-free batches via MPI_Alltoallv on the
simulation communicator, excluding NG's shared-memory service ranks. Results
return in owner order with 64-bit IDs checked. No changes are applied if any rank
reports a chemistry error. Zero-work ranks participate. `generic_comm` is not used.

Current scope: non-comoving HLLD hydro/MHD using thermal energy. Entropy evolution,
other EOS/cooling/star-formation modules and cosmological drift factors are rejected
rather than evaluated with a fixed gamma. Radiation-rate fields exist in the work
packet, but the NG module currently supplies zero radiation; connecting a transport
or background spectrum is separate work. Multiple-rank **NG host** execution still
requires Linux because of NG's existing shared-memory implementation; the chemistry
MPI adapter itself runs on macOS.

Enable `CHEMISTRY`, `RIEMANN_HLLD` and the desired canonical chemistry options in
NG's configuration. For example, `CHEMISTRY_SPECIES_HELIUM`,
`CHEMISTRY_HYBRID_IMPLICIT`, and `CHEMISTRY_ENERGY_IMPLICIT`. NG's current MHD code
also requires `OUTPUT_CURRENT_DENSITY` in the tested `MHD_INITIALIZE_A_FROM_B` build.
All six module parameters are required in the parameter file:

```text
ChemistryTableRoot /Users/j/Desktop/codex/1ZONE/src/chemistry
ChemistryInitialMetallicity 0
ChemistryInitialIonizedFraction 1e-4
ChemistryInitialMolecularFraction 1e-6
ChemistryCMBTemperature 2.728
ChemistryBalanceWork 0
```

Metallicity is in solar units. Initial fractions are n(HII)/nH and n(H2)/nH;
their sum with twice the molecular fraction must not exceed one. They apply only
to ICs without chemistry fields. Complete chemical snapshots carry
`ChemicalAbundances`, `ChemistryMetallicity`, `ChemistryGamma` and
`ChemistryNetworkSignature`. Custom ICs supplying abundances must supply the matching
signature as well. Binary restarts require the same particle layout and species
network; use snapshots for supported changes in host storage layout.

Current host integration is in `/Users/j/Desktop/codex/arepo2-onechem`.
Build and run its sink + H/He chemistry fixture on macOS:

```sh
bash /Users/j/Desktop/codex/arepo2-onechem/tools/build_sink_macos.sh chemistry
python3 /Users/j/Desktop/codex/arepo2-onechem/examples/sink_accretion/run_main_loop.py \
  /Users/j/Desktop/codex/arepo2-onechem/Arepo2-sink-chemistry \
  /tmp/new_sink_chemistry_validation chemistry
```

The host includes `/Users/j/Desktop/codex/1ZONE/src/chemistry/mk/arepo_ng.mk`.
`CHEMISTRY_ROOT` defaults to the adjacent chemistry source tree; LAPACK/BLAS
libraries can be overridden with `CHEMISTRY_LAPACK_LIBS`.
The standalone MPI adapter test can use the generated host configuration:

```sh
make -C /Users/j/Desktop/codex/1ZONE/src/chemistry arepo-ng-mpi-check \
  NG_BUILD_DIR=/Users/j/Desktop/codex/arepo2-onechem/.build-sink-chemistry \
  NG_GSL_LIBS='-L/opt/homebrew/lib -lgsl -lgslcblas' \
  NG_LINALG_LIBS='-llapack -lblas'
```

The independent chemistry-only fixture in
`/Users/j/Desktop/codex/1ZONE/src/chemistry/tests/run_arepo_ng_smoke.py`
requires a host binary without sink options (its parameter file has no sink parameters).
The smoke output directory must not exist. The fixture requires numpy/h5py and
an H/He build. It compares uninterrupted, binary-restarted and snapshot-restarted
runs, checks pressure/gamma consistency, composition-dependent temperature floors,
nonzero hydro transport with conserved total metallicity/hydrogen, and rejects a
mismatched network signature.
The MPI test covers 1/2/3 ranks, empty owners, multiple batches, local/balanced
numerical equality, 64-bit IDs and transactional failure. These are integration
checks, not an accuracy/convergence study of multi-species hydrodynamics.


Earlier prototype validation on 2026-09-29 (before the current sink integration): the NG hydro build passed the normal build, option and
documentation checks; the HLLD/MHD variant linked successfully. The MPI adapter
passed all three rank counts. The one-rank integration fixture passed, including
bit-identical final fields across uninterrupted/binary-restarted/snapshot-restarted
uniform runs. Twelve changed NG translation units also passed syntax checks with
chemistry disabled. End-to-end multi-rank NG and refinement evolution remain
unverified here; NG rejects multi-rank runs on macOS before chemistry starts.

Current sink-host validation on 2026-09-29: H/He chemistry with sink formation,
full/partial accretion and merger passed single-rank hydro/gravity evolution,
binary restart versus continuous comparison, and snapshot reservoir conservation.
Sink reservoirs store material transferred from gas; unspecified pre-existing sink
composition is not inferred. See
`/Users/j/Desktop/codex/arepo2-onechem/SINK_ACCRETION_TEST_REPORT.md` for inputs,
limitations and output locations. Sink-enabled MHD and multi-rank end-to-end runs
are not covered by these results.
