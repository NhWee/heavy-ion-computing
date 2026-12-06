#!/usr/bin/env bash
# Module 10: build the hadronic transport SMASH (afterburner after particlization)
# at a pinned release, into external/SMASH (gitignored).
#
#   bash scripts/m10_build_smash.sh                 # in the hic env (conda pythia8 8.312, gsl, cmake, compilers)
#   PYTHIA8_CONFIG=/path/to/pythia8-config bash scripts/m10_build_smash.sh
#
# SMASH (GPL-3.0) https://github.com/smash-transport/smash
#   Weil et al., PRC 94 054905 (2016) [arXiv:1606.06642]; cite the release used.
# SMASH-3.2 requires exactly Pythia 8.312 -- the version of the hic env's
# conda-forge pythia8 (later SMASH releases need 8.315 / 8.316).
# Also needs Eigen3:   micromamba install -n hic -c conda-forge eigen   (or apt install libeigen3-dev)
set -euo pipefail
cd "$(dirname "$0")/.."
ROOT=$(pwd)
EXT=$ROOT/external
SMASH_URL=https://github.com/smash-transport/smash
SMASH_TAG=SMASH-3.2
SMASH_REV=a4ba6f4b399e372837635038c31f6cbaab348b13     # the commit of tag SMASH-3.2

P8C=${PYTHIA8_CONFIG:-$(command -v pythia8-config || true)}
if [[ -z "$P8C" || ! -x "$P8C" ]]; then
  echo "ERROR: pythia8-config not found (conda activate hic, or set PYTHIA8_CONFIG)"; exit 1
fi
P8V=$("$P8C" --version 2>/dev/null || true)
if [[ "$P8V" != "8.312" ]]; then
  echo "ERROR: $SMASH_TAG needs Pythia 8.312; $P8C reports '$P8V'"; exit 1
fi
EIGEN_OK=0
for d in "${CONDA_PREFIX:-/nonexistent}/include/eigen3" /usr/include/eigen3 /usr/local/include/eigen3; do
  [[ -f "$d/Eigen/Core" ]] && EIGEN_OK=1
done
if (( ! EIGEN_OK )); then
  echo "ERROR: Eigen3 headers not found: micromamba install -n hic -c conda-forge eigen  (or apt install libeigen3-dev)"; exit 1
fi

if [[ ! -d "$EXT/SMASH/.git" ]]; then
  git clone -q "$SMASH_URL" "$EXT/SMASH"
fi
(cd "$EXT/SMASH" && { git cat-file -e "$SMASH_REV^{commit}" 2>/dev/null || git fetch -q --tags origin; } \
   && git -c advice.detachedHead=false checkout -q "$SMASH_REV")
mkdir -p "$EXT/SMASH/build"
CM=(-DCMAKE_BUILD_TYPE=Release -DPythia_CONFIG_EXECUTABLE="$P8C" -DCMAKE_POLICY_VERSION_MINIMUM=3.5)
[[ -n "${CONDA_PREFIX:-}" ]] && CM+=("-DCMAKE_PREFIX_PATH=$CONDA_PREFIX" "-DGSL_ROOT_DIR=$CONDA_PREFIX")
(cd "$EXT/SMASH/build" && cmake .. "${CM[@]}" > cmake.log 2>&1 || { tail -30 cmake.log; exit 1; })
(cd "$EXT/SMASH/build" && make -j"${SMASH_JOBS:-$(nproc)}" smash > make.log 2>&1 || { tail -40 make.log; exit 1; })
test -x "$EXT/SMASH/build/smash" || { echo "ERROR: smash not built"; exit 1; }
python3 - "$EXT" "$SMASH_URL" "$SMASH_TAG" "$(cd "$EXT/SMASH" && git rev-parse HEAD)" "$P8V" <<'EOF'
import json, sys, pathlib
ext, url, tag, rev, p8 = sys.argv[1:]
f = pathlib.Path(ext) / "hydro_versions.json"
d = json.loads(f.read_text()) if f.exists() else {}
d["SMASH"] = {"url": url, "tag": tag, "commit": rev, "license": "GPL-3.0", "pythia": p8}
f.write_text(json.dumps(d, indent=1) + "\n")
EOF
echo "OK: external/SMASH/build/smash ($SMASH_TAG, Pythia $P8V)"
