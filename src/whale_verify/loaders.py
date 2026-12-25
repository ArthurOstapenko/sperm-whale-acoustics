"""Hygienic data loaders for public sperm whale coda datasets.

Design rules:
- Parse both dd/mm/yyyy and dd-mm-yyyy date formats in DominicaCodas.csv.
- Decode Hebrew month tokens in the retagged Dominica table using Unicode escapes.
- Keep alphanumeric coda identifiers in S02 instead of dropping them with int(float(...)).
- Provide explicit primary-tag-per-date and physical-coda deduplication helpers.
- Flag 5 ms and 12.5 ms quantization grids in S02.
"""
from __future__ import annotations

import collections
import csv
import math
import re
import statistics
from pathlib import Path
from typing import Any

# Unicode escapes for localized month names appearing in the retagged Dominica CSV.
_MONTH_MAP = {
    "\u05de\u05e8\u05e5": 3,
    "\u05de\u05d0\u05d9": 5,
}

# Pre-registered chronological cutoffs inherited from prior audits.
# Note: these splits are reported transparently as reused chronological splits,
# not as blind pre-registered holdouts.
S02_CUTOFFS = {
    "FP": "2000-11-28",
    "PALI": "2013-02-14",
    "PO": "1987-04-20",
    "REG": "1987-05-13",
    "RI": "2007-04-29",
    "SH": "2007-02-08",
    "SI": "1999-03-15",
}
PACIFIC_CLANS = tuple(sorted(S02_CUTOFFS))
S13_SPLIT_DATE = "2015-03-31"


def safe_float(val: Any) -> float | None:
    if val is None:
        return None
    s = str(val).strip()
    if not s or s.lower() == "nan":
        return None
    try:
        x = float(s)
    except ValueError:
        return None
    return x if math.isfinite(x) else None


def parse_dominica_date(raw: str | None) -> str:
    """Parse both dd/mm/yyyy and dd-mm-yyyy into YYYY-MM-DD."""
    s = (raw or "").strip()
    m = re.match(r"^(\d{1,2})[/-](\d{1,2})[/-](\d{4})$", s)
    if not m:
        return ""
    d, mo, y = int(m.group(1)), int(m.group(2)), int(m.group(3))
    if not (1 <= mo <= 12 and 1 <= d <= 31):
        return ""
    return f"{y:04d}-{mo:02d}-{d:02d}"


def parse_s13_date(raw: str | None) -> str:
    """Parse dd-mm-yyyy including localized month tokens via Unicode escapes."""
    s = (raw or "").strip()
    parts = re.split(r"[-/]", s)
    if len(parts) != 3:
        return ""
    d_str, m_str, y_str = parts
    try:
        d = int(d_str)
        y = int(y_str)
        mo = _MONTH_MAP.get(m_str, None)
        if mo is None:
            mo = int(m_str)
    except ValueError:
        return ""
    if not (1 <= mo <= 12 and 1 <= d <= 31):
        return ""
    return f"{y:04d}-{mo:02d}-{d:02d}"


def parse_s02_date(raw: str | None) -> str:
    """Parse S02 ISO dates (YYYY-MM-DD) or dd/mm/yyyy while preserving incomplete tags."""
    s = (raw or "").strip()
    m = re.match(r"^(\d{4})-(\d{2})-(\d{2})", s)
    if m:
        return f"{m.group(1)}-{m.group(2)}-{m.group(3)}"
    m = re.match(r"^(\d{1,2})[/-](\d{1,2})[/-](\d{4})$", s)
    if m:
        a, b, y = int(m.group(1)), int(m.group(2)), int(m.group(3))
        if a <= 12 and b > 12:
            a, b = b, a
        return f"{y:04d}-{b:02d}-{a:02d}"
    return ""


def parse_coda_num(raw: Any, fallback: int = 0) -> int:
    s = str(raw or "").strip()
    if not s:
        return fallback
    try:
        return int(float(s))
    except ValueError:
        m = re.search(r"(\d+)$", s)
        return int(m.group(1)) if m else fallback


def extract_icis(row: dict[str, Any], max_k: int = 40) -> list[float]:
    out: list[float] = []
    for k in range(1, max_k + 1):
        v = safe_float(row.get(f"ICI{k}"))
        if v is not None and v > 0.0:
            out.append(v)
    return out


def extract_icis_contiguous(row: dict[str, Any], n_clicks: int, max_k: int = 40) -> list[float]:
    limit = min(max(0, n_clicks - 1), max_k)
    out: list[float] = []
    for k in range(1, limit + 1):
        v = safe_float(row.get(f"ICI{k}"))
        if v is None or v <= 0.0:
            return []
        out.append(v)
    return out


def is_5ms_grid(icis: list[float]) -> bool:
    if not icis:
        return False
    return all(int(round(x * 1000.0)) % 5 == 0 for x in icis)


def is_12p5ms_grid(icis: list[float]) -> bool:
    if not icis:
        return False
    return all(int(round(x * 1000.0)) % 25 in (0, 12, 13) for x in icis)


def load_s01_dominica(path: Path) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Load DominicaCodas.csv parsing both slash and hyphen date formats."""
    rows: list[dict[str, Any]] = []
    stats = {
        "total_rows": 0,
        "slash_dates": 0,
        "hyphen_dates": 0,
        "bad_dates": 0,
    }
    with path.open(encoding="utf-8-sig", newline="") as f:
        for line_idx, r in enumerate(csv.DictReader(f), start=2):
            stats["total_rows"] += 1
            raw_d = (r.get("Date") or "").strip()
            if "/" in raw_d:
                stats["slash_dates"] += 1
            elif "-" in raw_d:
                stats["hyphen_dates"] += 1
            dt = parse_dominica_date(raw_d)
            if not dt:
                stats["bad_dates"] += 1
                continue
            nf = safe_float(r.get("nClicks"))
            nc = int(round(nf)) if nf is not None else 0
            icis = extract_icis_contiguous(r, nc, max_k=9)
            dur = safe_float(r.get("Duration"))
            if dur is None and icis:
                dur = sum(icis)
            rows.append({
                "source": "S01",
                "line_no": line_idx,
                "coda_num": str(r.get("codaNUM2018") or "").strip(),
                "coda_num_int": parse_coda_num(r.get("codaNUM2018"), line_idx),
                "raw_date": raw_d,
                "date": dt,
                "year": int(dt[:4]),
                "clan": (r.get("Clan") or "").strip(),
                "coda_type": (r.get("CodaType") or "").strip(),
                "idn": (r.get("IDN") or "").strip(),
                "nc": nc,
                "dur": dur,
                "icis": icis,
            })
    return rows, stats


def load_swd(path: Path) -> list[dict[str, Any]]:
    """Load sperm-whale-dialogues.csv."""
    rows: list[dict[str, Any]] = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        for line_idx, r in enumerate(csv.DictReader(f), start=2):
            nf = safe_float(r.get("nClicks"))
            nc = int(round(nf)) if nf is not None else 0
            ts = safe_float(r.get("TsTo"))
            icis = extract_icis_contiguous(r, nc, max_k=40)
            dur = safe_float(r.get("Duration"))
            if dur is None and icis:
                dur = sum(icis)
            rows.append({
                "source": "SWD",
                "line_no": line_idx,
                "rec": (r.get("REC") or "").strip(),
                "tag": (r.get("REC") or "").strip()[:6],
                "ts": ts,
                "nc": nc,
                "dur": dur,
                "whale": str(r.get("Whale") or "").strip(),
                "icis": icis,
            })
    return rows


def load_s13(path: Path, require_valid_ipi: bool = False) -> list[dict[str, Any]]:
    """Load dswp-2014-2016-retagged-maor-2025.csv (retagged Dominica 2014 to 2016)."""
    rows: list[dict[str, Any]] = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        for line_idx, r in enumerate(csv.DictReader(f), start=2):
            dt = parse_s13_date(r.get("Date"))
            ts = safe_float(r.get("TsTo"))
            dur = safe_float(r.get("Duration"))
            nf = safe_float(r.get("nClicks"))
            if not dt or ts is None or dur is None or dur <= 0.0 or nf is None:
                continue
            nc = int(round(nf))
            if nc < 3:
                continue
            icis = extract_icis_contiguous(r, nc, max_k=40)
            ipis_raw = [safe_float(r.get(f"IPI{k}")) for k in range(1, min(nc + 1, 41))]
            ipis_valid = [x for x in ipis_raw if x is not None and 1.0 < x < 10.0]
            if require_valid_ipi and not ipis_valid:
                continue
            rows.append({
                "source": "S13",
                "line_no": line_idx,
                "coda_num": str(parse_coda_num(r.get("codaNUM2018"), line_idx)),
                "coda_num_raw": str(r.get("codaNUM2018") or "").strip(),
                "date": dt,
                "year": int(dt[:4]),
                "tag": (r.get("Tag") or "").strip(),
                "rec": (r.get("REC") or "").strip(),
                "ts": ts,
                "dur": dur,
                "nc": nc,
                "focal": str(r.get("Focal") or "").strip(),
                "whale": str(r.get("Whale") or "").strip(),
                "name": str(r.get("Name") or "").strip(),
                "unit": str(r.get("Unit") or "").strip(),
                "guy_type": str(r.get("guy_coda_type") or "").strip(),
                "dt_type": str(r.get("decision_tree_coda_type") or "").strip(),
                "tag_on": str(r.get("TagOnTime") or "").strip(),
                "icis": icis,
                "icis_padded": [(safe_float(r.get(f"ICI{k}")) or 0.0) for k in range(1, 41)],
                "ipis_raw": ipis_raw,
                "ipi_med": statistics.median(ipis_valid) if ipis_valid else None,
            })
    return rows


def select_primary_tag_per_date(s13_rows: list[dict[str, Any]]) -> tuple[dict[str, str], list[dict[str, Any]]]:
    """Select the single tag with the most codas per date to remove dual-tag duplicates."""
    counts = collections.Counter((r["date"], r["tag"]) for r in s13_rows)
    dates = sorted({r["date"] for r in s13_rows})
    primary: dict[str, str] = {}
    for d in dates:
        cands = sorted(((n, t) for (dd, t), n in counts.items() if dd == d), key=lambda x: (-x[0], x[1]))
        primary[d] = cands[0][1]
    filtered = [r for r in s13_rows if r["tag"] == primary[r["date"]]]
    return primary, filtered


def same_click_pattern(icis_a: list[float], icis_b: list[float], tol: float = 0.002) -> bool:
    if len(icis_a) != len(icis_b) or not icis_a:
        return False
    return max(abs(a - b) for a, b in zip(icis_a, icis_b)) < tol


def deduplicate_dominica_ec1(
    s01_rows: list[dict[str, Any]],
    s13_rows: list[dict[str, Any]],
    tol: float = 0.002,
) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Build a single-row-per-physical-coda Dominica EC1 table.

    Uses S01 EC1 rows keyed by codaNUM2018, removes any duplicate click pattern
    within the same date, and tracks which rows overlap S13 primary tags so
    physical codas are never counted twice.
    """
    primary_map, s13_prim = select_primary_tag_per_date(s13_rows)
    s13_by_cnum = {r["coda_num"]: r for r in s13_prim}
    s13_all_cnums = {r["coda_num"] for r in s13_rows}

    seen_cnums: set[str] = set()
    seen_patterns: dict[tuple[str, int], list[list[float]]] = collections.defaultdict(list)
    out: list[dict[str, Any]] = []
    n_s01_ec1 = 0
    n_dup_cnum = 0
    n_dup_pat = 0
    n_in_s13 = 0

    for r in s01_rows:
        if r["clan"] != "EC1" or not r["icis"]:
            continue
        n_s01_ec1 += 1
        cn = r["coda_num"]
        if cn and cn in seen_cnums:
            n_dup_cnum += 1
            continue
        key = (r["date"], r["nc"])
        if any(same_click_pattern(r["icis"], prev, tol=tol) for prev in seen_patterns[key]):
            n_dup_pat += 1
            continue
        if cn:
            seen_cnums.add(cn)
        seen_patterns[key].append(r["icis"])
        in_s13 = cn in s13_all_cnums
        if in_s13:
            n_in_s13 += 1
        s13_match = s13_by_cnum.get(cn)
        rec = dict(r)
        rec["in_s13"] = in_s13
        rec["s13_tag"] = s13_match["tag"] if s13_match else ""
        rec["s13_focal"] = s13_match["focal"] if s13_match else ""
        rec["s13_whale"] = s13_match["whale"] if s13_match else ""
        rec["s13_primary_date"] = r["date"] in primary_map
        out.append(rec)

    meta = {
        "s01_ec1_input": n_s01_ec1,
        "dropped_dup_coda_num": n_dup_cnum,
        "dropped_dup_pattern": n_dup_pat,
        "unique_ec1_codas": len(out),
        "overlap_with_s13": n_in_s13,
    }
    return out, meta


def load_s02_pacific(path: Path) -> tuple[list[dict[str, Any]], dict[str, int]]:
    """Load pacific_coda_data.csv safely preserving alphanumeric coda IDs and grid flags."""
    rows: list[dict[str, Any]] = []
    stats = {
        "total_rows": 0,
        "missing_full_date": 0,
        "alphanumeric_coda_num": 0,
        "invalid_icis": 0,
    }
    with path.open(encoding="utf-8-sig", newline="") as f:
        for line_idx, r in enumerate(csv.DictReader(f), start=2):
            stats["total_rows"] += 1
            raw_cn = str(r.get("coda_number") or "").strip()
            if raw_cn:
                try:
                    int(float(raw_cn))
                except ValueError:
                    stats["alphanumeric_coda_num"] += 1
            nf = safe_float(r.get("nclicks"))
            nc = int(round(nf)) if nf is not None else 0
            if nc < 3:
                stats["invalid_icis"] += 1
                continue
            icis = extract_icis_contiguous(r, nc, max_k=40)
            if len(icis) != nc - 1:
                stats["invalid_icis"] += 1
                continue
            raw_d = str(r.get("date") or "").strip()
            dt = parse_s02_date(raw_d)
            if not dt:
                stats["missing_full_date"] += 1
            yf = safe_float(r.get("year"))
            yr = int(round(yf)) if yf is not None else (int(dt[:4]) if dt else 0)
            wcc = safe_float(r.get("within_clan_correlation"))
            rows.append({
                "source": "S02",
                "line_no": line_idx,
                "coda_num_raw": raw_cn,
                "coda_num_int": parse_coda_num(raw_cn, line_idx),
                "clan": str(r.get("clan_name") or "").strip(),
                "loc": str(r.get("loc") or "").strip(),
                "raw_date": raw_d,
                "date": dt,
                "year": yr,
                "lat": safe_float(r.get("latitude")),
                "lon": safe_float(r.get("longitude")),
                "within_clan_corr": wcc,
                "coda_type": str(r.get("coda_type") or "").strip(),
                "nc": nc,
                "dur": sum(icis),
                "icis": icis,
                "is_5ms": is_5ms_grid(icis),
                "is_12p5ms": is_12p5ms_grid(icis),
            })
    return rows, stats


def load_s03_galapagos(path: Path) -> list[dict[str, Any]]:
    """Load codasp.galapagos.20260423.csv."""
    rows: list[dict[str, Any]] = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        for line_idx, r in enumerate(csv.DictReader(f), start=2):
            icis = extract_icis(r, max_k=25)
            d_raw = str(r.get("date") or "").strip()
            dt = f"{d_raw[:4]}-{d_raw[4:6]}-{d_raw[6:8]}" if len(d_raw) == 8 and d_raw.isdigit() else d_raw
            rows.append({
                "source": "S03",
                "line_no": line_idx,
                "coda_num": str(r.get("codanum") or "").strip(),
                "date": dt,
                "autovbycoda": str(r.get("autovbycoda") or "").strip(),
                "autovpkcodastr": str(r.get("autovpkcodastr") or "").strip(),
                "mean_pk1": safe_float(r.get("mean_pk1")),
                "mean_pk2": safe_float(r.get("mean_pk2")),
                "nc": len(icis) + 1,
                "dur": sum(icis),
                "icis": icis,
            })
    return rows


def load_s05_birth(path: Path) -> list[dict[str, Any]]:
    """Load Haifa_annotations.csv (2023 Dominica birth encounter)."""
    rows: list[dict[str, Any]] = []
    with path.open(encoding="utf-8-sig", newline="") as f:
        for line_idx, r in enumerate(csv.DictReader(f), start=2):
            icis = extract_icis(r, max_k=40)
            ts = safe_float(r.get("TfS"))
            if ts is None or not icis:
                continue
            rows.append({
                "source": "S05",
                "line_no": line_idx,
                "rec": str(r.get("Recording") or "").strip(),
                "ts": ts,
                "end": ts + sum(icis),
                "seg_whale": str(r.get("SegmentWhale") or "").strip(),
                "nc": len(icis) + 1,
                "dur": sum(icis),
                "icis": icis,
            })
    return rows


def split_bouts(rows: list[dict[str, Any]], key_fn, ts_key: str = "ts", gap_s: float = 30.0, min_len: int = 5):
    grouped: dict[Any, list[dict[str, Any]]] = collections.defaultdict(list)
    for r in rows:
        grouped[key_fn(r)].append(r)
    bouts: list[list[dict[str, Any]]] = []
    for k in sorted(grouped):
        seq = sorted(grouped[k], key=lambda x: x[ts_key])
        cur = [seq[0]]
        for r in seq[1:]:
            if r[ts_key] - cur[-1][ts_key] > gap_s:
                if len(cur) >= min_len:
                    bouts.append(cur)
                cur = [r]
            else:
                cur.append(r)
        if len(cur) >= min_len:
            bouts.append(cur)
    return bouts
