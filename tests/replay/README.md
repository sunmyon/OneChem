# Energy solver regressions

Run `make check-energy` for all three checks.

- `check-energy-replay` compares three captured AREPO steps under two Newton residual gates.
- `check-energy-rejection` covers the charge boundary, Newton recovery, final-state handling and a cold cell.
- `check-energy-bisection` exercises the production bisection loop with a known root, a rejected trial, NaN at the first and fourth midpoints, and both signs of infinity. Failed trials must stop the search without changing either output.

## Replay references

The input records are unchanged. Commit `c1e1d31` removed the reduction of
incident H I photoionization and heating rates in strongly irradiated gas.
That change raised both temperatures for cell 1333015846. The references
below also include the shared physical constants and updated chemistry.
They are regression baselines for a single step, not independently measured
gas temperatures.

| Cell | Final temperature (K) | Tolerance (K) |
| --- | ---: | ---: |
| 1333015846 call 1 | 37705.47 | 0.5 |
| 1333015846 call 2 | 48671.59 | 1.0 |
| 1339855177 | 7964.52 | 0.2 |

## Assertions

Both binaries must report their configured gate (1000 or 1), converge,
return finite positive temperature and specific thermal energy, and emit
finite nonnegative abundances for all saved species. The final normalized
energy residual must be below 1e-3. Each temperature must agree with the
reference and with the other gate within the tolerance above.

The default build must complete without failed trials. Gate 1 can converge
without any failed trials since the Newton updates in `c1e1d31`. The
independent bisection test exercises the failure path deterministically.

The captured cases predate the species-dependent helium continuum cooling
default. Their flags explicitly set `CHEMISTRY_HELIUM_COOLING=0` to reproduce
the original physics; new helium-enabled builds default to `1`.

The captured cases also retain `CHEMISTRY_UPDATE_CORE_LENGTH=0`: their original
solver used the host-supplied length rather than recomputing it at each trial.
