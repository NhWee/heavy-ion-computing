#!/usr/bin/env python3
"""Fetch whole HEPData records (every table, YAML) for the Pb-Pb comparisons
of Modules 7, 9 and 10, and write one provenance JSON per record.

    python scripts/fetch_hepdata_records.py            # all records below
    python scripts/fetch_hepdata_records.py ins1419244 # one record
    python scripts/fetch_hepdata_records.py --check    # verify files against the JSONs

For each record, in order:
  1. GET https://www.hepdata.net/record/<rec>?format=json&light=true and check
     that its arXiv number equals the one below (nothing is written otherwise);
  2. GET the INSPIRE record (https://inspirehep.net/api/literature/<id>) for the
     title and journal reference -- they are recorded from INSPIRE, not typed;
  3. GET https://www.hepdata.net/download/submission/<rec>/<version>/yaml (a
     .tar.gz of every table), extract it into data/raw/hepdata/<rec>/ (payload,
     gitignored) with tarfile's "data" filter (no absolute paths, no links out);
  4. write data/raw/hepdata_<rec>.json (committed): identifiers, version, UTC
     time, sha256 of the archive and of every table file, table descriptions.

Network note (2026-12): HEPData's Cloudflare front end answers browser-like
User-Agents with a JavaScript challenge (HTTP 403), and refuses Python's urllib
whatever its User-Agent, but serves plain curl.  This script therefore downloads
with curl and its default headers -- the opposite of what
scripts/m02_fetch_hepdata.py needed in 2026-11 (troubleshooting #31).
"""
from __future__ import annotations

import argparse
import datetime as dt
import hashlib
import io
import json
import pathlib
import sys
import tarfile

import yaml

ROOT = pathlib.Path(__file__).resolve().parents[1]
RAW = ROOT / "data" / "raw"
HEPDATA = "https://www.hepdata.net"
INSPIRE = "https://inspirehep.net/api/literature"

# record -> what we use it for.  arXiv numbers are the identity check.
REGISTRY = {
    "ins1784041": {"arxiv": "2003.02394", "experiment": "ALICE", "used_by": ["m02"],
                   "use": "pp 13 TeV: pi/K/p spectra per V0M class, particle ratios and <pT> vs multiplicity"},
    "ins1410589": {"arxiv": "1512.06104", "experiment": "ALICE", "used_by": ["m07", "m10"],
                   "use": "dN_ch/deta (|eta|<0.5) and <N_part> vs centrality, Pb-Pb 5.02 TeV (Tables 1-3)"},
    "ins1419244": {"arxiv": "1602.01119", "experiment": "ALICE", "used_by": ["m10"],
                   "use": "charged-hadron v2{2}, v3{2} vs centrality (Tables 1-2) and vs pT (Tables 7-8)"},
    "ins1759506": {"arxiv": "1910.07678", "experiment": "ALICE", "used_by": ["m10"],
                   "use": "pi/K/p pT spectra (Tables 1, 3, 5) and K/pi, p/pi vs centrality (Tables 11, 13)"},
    "ins1496050": {"arxiv": "1611.01664", "experiment": "CMS", "used_by": ["m09"],
                   "use": "charged-hadron R_AA(pT) in centrality classes (Tables 8-13)"},
    "ins1511868": {"arxiv": "1702.00630", "experiment": "CMS", "used_by": ["m09"],
                   "use": "charged-hadron v2{SP}(pT) up to 100 GeV/c (Tables 1-7)"},
    "ins2075431": {"arxiv": "2205.00682", "experiment": "ATLAS", "used_by": ["m09"],
                   "use": "dijet x_J distributions, pp and Pb-Pb 0-80 %, R = 0.4 (self-normalised tables)"},
}


def get(url: str, timeout: int = 300) -> bytes:
    """Plain curl.  urllib (any User-Agent) and browser-like headers get HTTP 403
    from HEPData's Cloudflare front end; curl's default client passes."""
    import shutil
    import subprocess
    if not shutil.which("curl"):
        raise RuntimeError("curl not found")
    out = subprocess.run(["curl", "-sS", "-L", "--fail", "--max-time", str(timeout), "--retry", "2", url],
                         capture_output=True)
    if out.returncode != 0:
        raise RuntimeError(f"curl failed for {url}: {out.stderr.decode(errors='replace').strip()}")
    return out.stdout


def sha256(b: bytes) -> str:
    return hashlib.sha256(b).hexdigest()


def fetch(rec: str) -> int:
    reg = REGISTRY[rec]
    print(f"=== {rec} (arXiv {reg['arxiv']}, {reg['experiment']})")
    meta_all = json.loads(get(f"{HEPDATA}/record/{rec}?format=json&light=true"))
    meta = meta_all.get("record", meta_all)
    arxiv = str(meta.get("arxiv_id", "")).replace("arXiv:", "")
    version = int(meta_all.get("version") or meta.get("version") or 1)
    if arxiv != reg["arxiv"]:
        print(f"ABORT: HEPData record {rec} has arXiv {arxiv!r}, expected {reg['arxiv']}")
        return 1
    inspire_id = rec.removeprefix("ins")
    ins = json.loads(get(f"{INSPIRE}/{inspire_id}?fields=titles,publication_info,dois,collaborations"))["metadata"]
    pub = (ins.get("publication_info") or [{}])[0]
    journal = pub.get("pubinfo_freetext") or " ".join(
        str(x) for x in (pub.get("journal_title"), pub.get("journal_volume"),
                         f"({pub.get('year')})" if pub.get("year") else None,
                         pub.get("artid") or pub.get("page_start")) if x)
    title = ins["titles"][0]["title"]
    print(f"    title  : {title[:100]}")
    print(f"    journal: {journal}   HEPData version {version}")

    url = f"{HEPDATA}/download/submission/{rec}/{version}/yaml"
    blob = get(url)
    out = RAW / "hepdata" / rec
    out.mkdir(parents=True, exist_ok=True)
    tables = {}
    with tarfile.open(fileobj=io.BytesIO(blob), mode="r:gz") as tf:
        for m in tf.getmembers():
            if not m.isfile() or not m.name.endswith(".yaml"):
                continue
            data = tf.extractfile(m).read()
            name = pathlib.PurePosixPath(m.name).name          # flatten: no directories from the archive
            (out / name).write_bytes(data)
            tables[name] = sha256(data)
    desc = {}
    sub = out / "submission.yaml"
    if sub.exists():
        for d in yaml.safe_load_all(sub.read_text()):
            if d and "name" in d and "data_file" in d:
                desc[d["data_file"]] = {"name": d["name"], "description": (d.get("description") or "").strip()}
    prov = {
        "verified": True,
        "_status": ("fetched by scripts/fetch_hepdata_records.py; the HEPData record's arXiv number was "
                    "checked against the registry; title and journal are copied from INSPIRE"),
        "experiment": reg["experiment"], "title": title, "arxiv": reg["arxiv"],
        "inspire_id": inspire_id, "journal": journal,
        "doi_paper": (ins.get("dois") or [{}])[0].get("value"),
        "hepdata": {"record": rec, "version": version, "record_url": f"{HEPDATA}/record/{rec}",
                    "archive_url": url},
        "use": reg["use"], "used_by": reg["used_by"],
        "downloaded_utc": dt.datetime.now(dt.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "archive_sha256": sha256(blob),
        "payload_dir": f"data/raw/hepdata/{rec}",
        "tables_sha256": dict(sorted(tables.items())),
        "tables": {k: v for k, v in sorted(desc.items())},
    }
    pj = RAW / f"hepdata_{rec}.json"
    pj.write_text(json.dumps(prov, indent=1, ensure_ascii=False) + "\n")
    print(f"    {len(tables)} YAML files -> {out.relative_to(ROOT)};  provenance -> {pj.relative_to(ROOT)}")
    return 0


def check() -> int:
    bad = 0
    for rec in REGISTRY:
        pj = RAW / f"hepdata_{rec}.json"
        if not pj.exists():
            print(f"{rec}: no provenance JSON (run this script)"); bad += 1; continue
        prov = json.loads(pj.read_text())
        for name, h in prov["tables_sha256"].items():
            f = RAW / "hepdata" / rec / name
            if not f.exists() or sha256(f.read_bytes()) != h:
                print(f"{rec}: {name} missing or changed"); bad += 1
    print("all HEPData tables present and unchanged" if not bad else f"{bad} problem(s)")
    return 1 if bad else 0


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("records", nargs="*", help=f"subset of {list(REGISTRY)}")
    ap.add_argument("--check", action="store_true")
    a = ap.parse_args()
    if a.check:
        return check()
    rc = 0
    for rec in a.records or REGISTRY:
        rc |= fetch(rec)
    return rc


if __name__ == "__main__":
    sys.exit(main())
