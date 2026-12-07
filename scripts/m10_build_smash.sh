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
# Also needs Eigen 3 (header-only).  An Eigen 3.x in the env or the system is used;
# otherwise (conda-forge's eigen is now 5.x, which SMASH-3.2's FindEigen3 cannot read)
# the pinned Eigen 3.4.0 headers are fetched into external/eigen-3.4.0 (sha256-checked).
#   EIGEN3_INCLUDE_DIR=/path/to/eigen3 bash scripts/m10_build_smash.sh   # force a directory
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
# SMASH-3.2's cmake/FindEigen3.cmake reads EIGEN_{WORLD,MAJOR,MINOR}_VERSION from
# Eigen/src/Core/util/Macros.h.  Eigen >= 5 defines them in Eigen/Version instead, so the
# module sees version ".." and stops ("at least version 3.0 is required").
EIGEN_VER=3.4.0
EIGEN_SHA256=8586084f71f9bde545ee7fa6d00288b264a2b7ac3607b974e54d13e7162c1c72
eigen_version() {   # the version FindEigen3 would read from $1, empty if it cannot read one
  local h="$1/Eigen/src/Core/util/Macros.h" w m n
  [[ -f "$h" ]] || return 0
  w=$(sed -nE 's/^#[ \t]*define[ \t]+EIGEN_WORLD_VERSION[ \t]+([0-9]+).*/\1/p' "$h")
  m=$(sed -nE 's/^#[ \t]*define[ \t]+EIGEN_MAJOR_VERSION[ \t]+([0-9]+).*/\1/p' "$h")
  n=$(sed -nE 's/^#[ \t]*define[ \t]+EIGEN_MINOR_VERSION[ \t]+([0-9]+).*/\1/p' "$h")
  if [[ -n "$w" && -n "$m" && -n "$n" ]]; then echo "$w.$m.$n"; fi
}
EIGEN_DIR=${EIGEN3_INCLUDE_DIR:-}
if [[ -z "$EIGEN_DIR" ]]; then
  for d in "${CONDA_PREFIX:-/nonexistent}/include/eigen3" /usr/include/eigen3 /usr/local/include/eigen3; do
    [[ -f "$d/Eigen/Core" ]] || continue
    v=$(eigen_version "$d")
    if [[ "$v" == 3.* ]]; then EIGEN_DIR=$d; break; fi
    vs=$(sed -nE 's/.*EIGEN_VERSION_STRING[ \t]+"([^"]*)".*/\1/p' "$d/Eigen/Version" 2>/dev/null || true)
    echo "note: skipping $d (Eigen ${vs:-?}); $SMASH_TAG needs Eigen 3"
  done
fi
if [[ -z "$EIGEN_DIR" ]]; then
  EIGEN_DIR=$EXT/eigen-$EIGEN_VER
  if [[ ! -f "$EIGEN_DIR/Eigen/Core" ]]; then
    mkdir -p "$EXT"; tgz=$EXT/eigen-$EIGEN_VER.tar.gz
    curl -fsSL -o "$tgz" "https://gitlab.com/libeigen/eigen/-/archive/$EIGEN_VER/eigen-$EIGEN_VER.tar.gz" \
      || { echo "ERROR: could not download Eigen $EIGEN_VER from gitlab.com"; rm -f "$tgz"; exit 1; }
    if ! echo "$EIGEN_SHA256  $tgz" | sha256sum -c --quiet -; then
      echo "ERROR: eigen-$EIGEN_VER.tar.gz sha256 mismatch"; rm -f "$tgz"; exit 1
    fi
    tar -xzf "$tgz" -C "$EXT" && rm -f "$tgz"
  fi
fi
EIGEN_V=$(eigen_version "$EIGEN_DIR")
if [[ "$EIGEN_V" != 3.* ]]; then
  echo "ERROR: no Eigen 3 headers in '$EIGEN_DIR' (read version '${EIGEN_V}')"; exit 1
fi
echo "Eigen $EIGEN_V: $EIGEN_DIR"

if [[ ! -d "$EXT/SMASH/.git" ]]; then
  git clone -q "$SMASH_URL" "$EXT/SMASH"
fi
(cd "$EXT/SMASH" && { git cat-file -e "$SMASH_REV^{commit}" 2>/dev/null || git fetch -q --tags origin; } \
   && git -c advice.detachedHead=false checkout -q "$SMASH_REV")
mkdir -p "$EXT/SMASH/build"
# ROOT / HepMC / Rivet output is not used (OSCAR only); off, so that a ROOT in the env
# (built with another C++ standard) cannot break the build
CM=(-DCMAKE_BUILD_TYPE=Release -DPythia_CONFIG_EXECUTABLE="$P8C" -DCMAKE_POLICY_VERSION_MINIMUM=3.5
    -DEIGEN3_INCLUDE_DIR="$EIGEN_DIR" -DTRY_USE_ROOT=OFF -DTRY_USE_HEPMC=OFF -DTRY_USE_RIVET=OFF)
[[ -n "${CONDA_PREFIX:-}" ]] && CM+=("-DCMAKE_PREFIX_PATH=$CONDA_PREFIX" "-DGSL_ROOT_DIR=$CONDA_PREFIX")
(cd "$EXT/SMASH/build" && cmake .. "${CM[@]}" > cmake.log 2>&1 || { tail -30 cmake.log; exit 1; })
(cd "$EXT/SMASH/build" && make -j"${SMASH_JOBS:-$(nproc)}" smash > make.log 2>&1 || { tail -40 make.log; exit 1; })
test -x "$EXT/SMASH/build/smash" || { echo "ERROR: smash not built"; exit 1; }
python3 - "$EXT" "$SMASH_URL" "$SMASH_TAG" "$(cd "$EXT/SMASH" && git rev-parse HEAD)" "$P8V" "$EIGEN_V" <<'EOF'
import json, sys, pathlib
ext, url, tag, rev, p8, eigen = sys.argv[1:]
f = pathlib.Path(ext) / "hydro_versions.json"
d = json.loads(f.read_text()) if f.exists() else {}
d["SMASH"] = {"url": url, "tag": tag, "commit": rev, "license": "GPL-3.0", "pythia": p8, "eigen": eigen}
f.write_text(json.dumps(d, indent=1) + "\n")
EOF
echo "OK: external/SMASH/build/smash ($SMASH_TAG, Pythia $P8V, Eigen $EIGEN_V)"
