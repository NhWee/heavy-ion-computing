#!/usr/bin/env python3
"""Record the versions that change results, as JSON (no host name or user).

    python scripts/env_fingerprint.py                      # print
    python scripts/env_fingerprint.py -o results/tables/env_fingerprint.json

Every item here has changed a result or broken a stage at least once
(docs/reproducibility.md): the PYTHIA version (8.312 vs 8.318 HIInfo, the
LHAGrid1 Python constructor), CMake's major version (MUSIC/iSS configure),
the external hydro commits, the Python stack.
"""
from __future__ import annotations

import argparse
import datetime as dt
import importlib
import json
import os
import pathlib
import platform
import shutil
import subprocess

ROOT = pathlib.Path(__file__).resolve().parents[1]


def _cmd(*args):
    if not shutil.which(args[0]):
        return None
    try:
        out = subprocess.run(args, capture_output=True, text=True, timeout=20)
        return (out.stdout or out.stderr).strip().splitlines()[0] if (out.stdout or out.stderr) else None
    except Exception:                                                   # noqa: BLE001
        return None


def _pkg(name):
    try:
        m = importlib.import_module(name)
    except Exception:                                                   # noqa: BLE001
        return None
    return getattr(m, "__version__", "installed")


def _pythia():
    out = {}
    for name in ("pythia8", "pythia8mc"):
        try:
            m = importlib.import_module(name)
        except Exception:                                               # noqa: BLE001
            continue
        info = {"module_file_kind": "conda" if "conda" in (getattr(m, "__file__", "") or "") or "envs" in (getattr(m, "__file__", "") or "") else "pip"}
        try:
            info["versionNumber"] = round(m.Pythia("", False).settings.parm("Pythia:versionNumber"), 3)
        except Exception as exc:                                        # noqa: BLE001
            info["error"] = str(exc)[:120]
        if not hasattr(m, "LHAGrid1"):                  # conda-forge pythia8 bindings: no PDF classes (#22)
            info["LHAGrid1_constructor"] = False
        else:
            try:
                m.LHAGrid1(2212, "no-such-grid.dat", "/nonexistent")
                info["LHAGrid1_constructor"] = True
            except TypeError as exc:
                info["LHAGrid1_constructor"] = "constructor" not in str(exc)
            except Exception:                                           # noqa: BLE001 -- missing file: it exists
                info["LHAGrid1_constructor"] = True
        out[name] = info
        break                                   # import only one PYTHIA library per process (#24)
    return out


def fingerprint():
    git = _cmd("git", "-C", str(ROOT), "rev-parse", "HEAD")
    dirty = _cmd("git", "-C", str(ROOT), "status", "--porcelain")
    hv = ROOT / "external" / "hydro_versions.json"
    return {
        "written_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "git_commit": git, "git_dirty": bool(dirty),
        "os": platform.system(), "kernel": platform.release(), "machine": platform.machine(),
        "wsl": "microsoft" in platform.release().lower(), "cpus": os.cpu_count(),
        "conda_env": pathlib.Path(os.environ["CONDA_PREFIX"]).name if os.environ.get("CONDA_PREFIX") else None,
        "python": platform.python_version(),
        "packages": {n: _pkg(n) for n in ("numpy", "scipy", "matplotlib", "uproot", "awkward", "fastjet",
                                          "pyhepmc", "yaml", "lhapdf")},
        "pythia": _pythia(),
        "tools": {"cmake": _cmd("cmake", "--version"), "c++": _cmd("c++", "--version"),
                  "gsl": _cmd("gsl-config", "--version"), "root": _cmd("root-config", "--version")},
        "hydro_codes": json.loads(hv.read_text()) if hv.exists() else None,
    }


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("-o", "--output")
    a = ap.parse_args()
    txt = json.dumps(fingerprint(), indent=1)
    if a.output:
        p = pathlib.Path(a.output); p.parent.mkdir(parents=True, exist_ok=True); p.write_text(txt + "\n")
        print(f"environment fingerprint -> {p}")
    else:
        print(txt)


if __name__ == "__main__":
    main()
