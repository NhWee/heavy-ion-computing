"""Read HEPData YAML tables fetched by scripts/fetch_hepdata_records.py.

A table is read only if its provenance JSON (data/raw/hepdata_<rec>.json) is
present, marked verified, and the file's sha256 matches the one recorded at
download -- so a figure can never silently use a different file than the one
whose source is in git.

    from hicpy.hepdata import table, available
    t = table("ins1419244", "Table1.yaml")
    col = t.column("V2{2, |DELTAETA|>1}")       # by header name (substring)
    col.y, col.stat, col.sys, col.total, t.xlo, t.xhi
"""
from __future__ import annotations

import hashlib
import json
import pathlib
from dataclasses import dataclass, field

import numpy as np
import yaml

ROOT = pathlib.Path(__file__).resolve().parents[2]
RAW = ROOT / "data" / "raw"


class MissingData(FileNotFoundError):
    pass


def provenance(record: str) -> dict:
    pj = RAW / f"hepdata_{record}.json"
    if not pj.exists():
        raise MissingData(f"{pj.relative_to(ROOT)} not found: run `python scripts/fetch_hepdata_records.py {record}`")
    prov = json.loads(pj.read_text())
    if not prov.get("verified"):
        raise MissingData(f"{pj.name} is not verified")
    return prov


def available(*records: str) -> bool:
    try:
        for r in records:
            prov = provenance(r)
            if not (RAW / "hepdata" / r).exists():
                return False
            del prov
        return True
    except MissingData:
        return False


def _num(v):
    try:
        return float(v)
    except (TypeError, ValueError):
        return np.nan


def _err_pair(e) -> tuple[float, float]:
    """(minus, plus) magnitudes of one HEPData error entry; percentages are
    returned as negative numbers to be resolved against the value."""
    if "symerror" in e:
        s = e["symerror"]
        if isinstance(s, str) and s.strip().endswith("%"):
            p = float(s.strip().rstrip("%"))
            return -p, -p
        return abs(_num(s)), abs(_num(s))
    a = e.get("asymerror", {})
    lo, hi = a.get("minus", 0.0), a.get("plus", 0.0)
    if isinstance(lo, str) and lo.strip().endswith("%"):
        return -abs(float(lo.strip().rstrip("%"))), -abs(float(str(hi).strip().rstrip("%")))
    return abs(_num(lo)), abs(_num(hi))


@dataclass
class Column:
    header: str
    qualifiers: dict
    y: np.ndarray
    stat: np.ndarray                 # symmetric (mean of +/-)
    sys: np.ndarray                  # all non-statistical sources in quadrature, symmetrised
    sys_sources: dict = field(default_factory=dict)

    @property
    def total(self) -> np.ndarray:
        return np.hypot(self.stat, self.sys)


@dataclass
class Table:
    record: str
    name: str
    xname: str
    x: np.ndarray                    # bin centre (or the value for point-like x)
    xlo: np.ndarray
    xhi: np.ndarray
    xlabels: list
    columns: list

    def column(self, key: str | int = 0, **qual) -> Column:
        """Column by index, or by a substring of its header name plus optional
        qualifier substrings, e.g. column("V2", CENTRALITY="30.0-40.0")."""
        if isinstance(key, int) and not qual:
            return self.columns[key]
        hits = []
        for c in self.columns:
            if isinstance(key, str) and key.upper() not in c.header.upper():
                continue
            if all(any(k.upper() in qk.upper() and str(v) in str(qv) for qk, qv in c.qualifiers.items())
                   for k, v in qual.items()):
                hits.append(c)
        if len(hits) != 1:
            raise KeyError(f"{self.record}/{self.name}: {len(hits)} columns match {key!r} {qual} "
                           f"(headers: {[c.header for c in self.columns]})")
        return hits[0]


def table(record: str, data_file: str) -> Table:
    prov = provenance(record)
    f = RAW / "hepdata" / record / data_file
    if not f.exists():
        raise MissingData(f"{f.relative_to(ROOT)} not found: run `python scripts/fetch_hepdata_records.py {record}`")
    raw = f.read_bytes()
    want = prov["tables_sha256"].get(data_file)
    if want != hashlib.sha256(raw).hexdigest():
        raise MissingData(f"{f.name} does not match the sha256 recorded in hepdata_{record}.json")
    doc = yaml.safe_load(raw)
    iv = doc["independent_variables"][0]
    xs, lo, hi, labels = [], [], [], []
    for v in iv["values"]:
        if "low" in v:
            lo.append(_num(v["low"])); hi.append(_num(v["high"])); xs.append(0.5 * (lo[-1] + hi[-1]))
            labels.append(f"{v['low']}-{v['high']}")
        else:
            val = v["value"]
            labels.append(str(val))
            if isinstance(val, str) and "-" in val.strip("-"):
                a, b = val.split("-", 1)
                lo.append(_num(a)); hi.append(_num(b)); xs.append(0.5 * (lo[-1] + hi[-1]))
            else:
                xs.append(_num(val)); lo.append(np.nan); hi.append(np.nan)
    cols = []
    for dv in doc["dependent_variables"]:
        quals = {q["name"]: q.get("value") for q in dv.get("qualifiers", [])}
        y, st, sy, sources = [], [], [], {}
        for i, v in enumerate(dv["values"]):
            val = _num(v.get("value"))
            y.append(val)
            s2_stat, s2_sys = 0.0, 0.0
            for e in v.get("errors", []):
                m, p = _err_pair(e)
                if m < 0:                                   # percentage
                    m, p = -m / 100 * abs(val), -p / 100 * abs(val)
                sym = 0.5 * (m + p)
                lab = str(e.get("label", "")).lower()
                if lab.startswith("stat"):
                    s2_stat += sym ** 2
                else:
                    s2_sys += sym ** 2
                    sources.setdefault(e.get("label", "sys"), [np.nan] * len(dv["values"]))[i] = sym
            st.append(np.sqrt(s2_stat)); sy.append(np.sqrt(s2_sys))
        cols.append(Column(dv["header"]["name"], quals, np.array(y), np.array(st), np.array(sy),
                           {k: np.array(v) for k, v in sources.items()}))
    return Table(record, data_file, iv["header"]["name"], np.array(xs), np.array(lo), np.array(hi), labels, cols)
