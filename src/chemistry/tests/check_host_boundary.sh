#!/bin/sh
set -eu

if find adapters -type d -name standalone -print | grep -q .; then
  echo "error: standalone host adapter directory is inside the chemistry core" >&2
  exit 1
fi

if rg -n 'CHEMISTRY_STANDALONE_HOST|chemdata_(in|out)|chemistry_standalone' \
    --glob '*.c' --glob '*.cc' --glob '*.cpp' --glob '*.h' --glob '*.hpp' --glob '*.mk' \
    --glob '!tests/**' .; then
  echo "error: standalone host contract leaked into portable production code" >&2
  exit 1
fi

selectors='ONECHEM_(ADAPTOR|MODE)|composition_mode|ChemistryCompositionMode|CHEMISTRY_COMPOSITION_(DEFAULT|ELEMENTS|SPECIES)'
if rg -n "$selectors" solver cooling reaction_network thermodynamics species.* chemistry_types.h chemistry_core.h chemistry_build_config.h; then
  echo "error: host composition selectors reached numerical code" >&2
  exit 1
fi

if rg -n '\b(XH|XHe|XD|[AY]_[A-Za-z]+_sun|CHEMISTRY_(HYDROGEN|HELIUM|DEUTERIUM)_NUCLEI_PER_BARYON)\b|#define [A-Za-z]+_number_fraction' \
    -g '*.cc' -g '*.h' -g '*.hpp' -g '!tests/**' . ../standalone; then
  echo "error: global abundance names returned to the portable calculation" >&2
  exit 1
fi

if rg -n 'chemistry_default_composition' solver cooling reaction_network thermodynamics species.cc; then
  echo "error: numerical code selected a default mixture" >&2
  exit 1
fi

# Check transitive headers as well as direct references, including unused macros.
for mode in 0 1 2; do
  "${CXX:-c++}" -std=c++17 -DONECHEM_ADAPTOR=1 -DONECHEM_MODE="$mode" \
    -include adapters/core_config.h -x c++ -fsyntax-only - <<'EOF'
#if defined(ONECHEM_ADAPTOR) || defined(ONECHEM_MODE)
#error host selectors leaked into core configuration
#endif
EOF
done

printf 'portable host-boundary check passed\n'
