"""Check the same captured chemistry steps under both Newton gates."""
import math
from pathlib import Path
import re
import subprocess
import sys

# c1e1d31 preserves the incident H I rates. These baselines also include
# the shared physical constants and the current primordial chemistry model.
CASES = (
    ("call1", "1333015846_call1", 37705.47, 0.5),
    ("call2", "1333015846_call2", 48671.59, 1.0),
    ("id1339855177", "1339855177", 7964.52, 0.2),
)
BUILDS = (("default", "./1ZONE_replay", 1000), ("gate1", "./1ZONE_replay_gate1", 1))


def finite(value):
    result = float(value)
    if not math.isfinite(result):
        raise ValueError(f"non-finite value {value}")
    return result


def replay(label, fixture, binary, gate, expected, tolerance):
    log = Path(f"build-replay-{label}.log")
    with log.open("w") as out:
        subprocess.run([binary, "--energy-step", str(fixture)], stdout=out,
                       stderr=subprocess.STDOUT, check=True)
    text = log.read_text()
    gates = re.findall(r"^\s*Newton residual gate\s*:\s*(\S+)", text, re.M)
    if not gates or any(finite(value) != gate for value in gates):
        raise ValueError(f"expected gate {gate}, found {gates}")
    if "CHEM_NOT_CONVERGED" in text:
        raise ValueError("chemistry non-convergence reported")
    if gate == 1000 and ("dT=nan" in text or "solve_bisection: non-finite" in text):
        raise ValueError("unexpected failed trial in default build")

    summary, *species = text.split("\nCHEM_STEP ")[-1].strip().splitlines()
    fields = dict(pair.split("=", 1) for pair in summary.split())
    if fields["converged"] != "1" or fields["status"] != "0":
        raise ValueError(f"step failed: {summary}")
    temperature = finite(fields["T_final_K"])
    if finite(fields["u_final_cgs"]) <= 0:
        raise ValueError("nonpositive final internal energy")
    required = set(re.findall(r"yi\[s(\w+)\]=", fixture.read_text()))
    abundances = dict(line.split("=", 1) for line in species)
    if not required or not required.issubset(abundances):
        raise ValueError(f"missing species: {required - abundances.keys()}")
    for name, value in abundances.items():
        if finite(value) < 0:
            raise ValueError(f"negative abundance {name}={value}")

    trials = [line for line in text.splitlines() if line.startswith("resid(e_new-e_old-de)=")]
    if not trials:
        raise ValueError("missing final energy residual")
    g, new, old = (finite(pair.rsplit("=", 1)[1]) for pair in trials[-1].split()[:3])
    residual = abs(g) / max(abs(new), abs(old), 1.)
    print(f"{label:23} gate={gate:4d} T={temperature:.8f} K residual={residual:.3e}")
    if residual >= 1.e-3:
        raise ValueError(f"energy residual {residual} exceeds tolerance")
    if abs(temperature - expected) > tolerance:
        raise ValueError(f"expected {expected} +/- {tolerance} K, got {temperature}")
    return temperature


def main():
    failures = []
    for case, record, expected, tol in CASES:
        fixture = Path(__file__).with_name(f"energy_step_{record}.txt")
        results = []
        for build, binary, gate in BUILDS:
            label = f"{case}_{build}"
            try:
                results.append(replay(label, fixture, binary, gate, expected, tol))
            except (ValueError, KeyError, OSError, subprocess.CalledProcessError) as error:
                failures.append(f"{label}: {error} (build-replay-{label}.log)")
        if len(results) == 2 and abs(results[0] - results[1]) > tol:
            failures.append(f"{case}: gates disagree by more than {tol} K")
    for failure in failures:
        print(f"FAIL: {failure}", file=sys.stderr)
    return int(bool(failures))


if __name__ == "__main__":
    sys.exit(main())
