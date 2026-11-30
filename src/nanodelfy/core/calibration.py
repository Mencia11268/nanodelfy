"""Statistical noise-calibration layer.

Separates signal reads from noise WITHOUT altering the deterministic
classification: it is an additive layer that adds per-read columns and a
summary section.

Method (empirical calibration, CRISPRLungo-like but non-parametric):

  1. The null hypothesis H0 is "the read is WT (unedited)". Under H0,
     a read only contains sequencing noise.
  2. The null distribution is estimated from the sample's OWN WT reads
     (WT and WT_PARTIAL classes): real reads with the same sequencing
     noise as the rest of the sample. If the sample does not have enough
     WT reads (minimum 20), the layer is disabled with a warning (or a
     WT control sample can be provided via `wt_control`).
  3. Per-read statistics (continuous, not censored):
       - max_d_wt:  the largest D operation in the CIGAR of the primary
                    alignment against WT (structural deletion evidence)
       - as_margin: AS(EDIT) − AS(WT) of the primary alignments
                    (alignment-preference evidence)
  4. Each read receives one-sided empirical p-values
        P(statistic of a WT read >= this read's statistic)
     and a significance flag (p < 0.05).

The summary includes the "expected number of false positives": the sum of
the p-values of reads classified as edited, i.e. how many of them would
be compatible with pure WT noise.

The deterministic classification (classifier rules) does NOT change: this
layer only annotates it with statistical significance.
"""
from __future__ import annotations

from bisect import bisect_left
from typing import Dict, List, Optional

from .classify import (
    Params, ReadEvidence, best_primary, alignment_score,
    WT_CLASSES, EDITED_CLASSES, NON_INFORMATIVE_CLASSES,
)

# Minimum number of WT reads to estimate the null; below it, disabled.
MIN_NULL_READS = 20
# Per-read significance threshold
P_SIG = 0.05


def read_noise_metrics(ev: ReadEvidence) -> Dict[str, int]:
    """Per-read noise statistics, independent of the read class.

    - max_d_wt:  largest D in the CIGAR of the primary WT alignment (nt, 0 if none)
    - as_margin: AS(EDIT) − AS(WT) of the best primary alignments
    """
    wt = best_primary(ev.wt_alns)
    ed = best_primary(ev.edit_alns)
    max_d = 0
    if wt is not None and wt.cigartuples:
        max_d = max((L for op, L in wt.cigartuples if op == 2), default=0)
    as_wt = alignment_score(wt) if wt is not None else 0
    as_ed = alignment_score(ed) if ed is not None else 0
    return {"max_d_wt": max_d, "as_margin": as_ed - as_wt}


def build_null_distribution(evidence: Dict[str, ReadEvidence],
                            classes: Dict[str, str]) -> Dict:
    """Empirical null distribution from reads classified as WT.

    Returns {'n': int, 'max_d_wt': [sorted], 'as_margin': [sorted]}.
    """
    null_d: List[int] = []
    null_m: List[int] = []
    for rid, ev in evidence.items():
        if classes.get(rid) not in WT_CLASSES:
            continue
        m = read_noise_metrics(ev)
        null_d.append(m["max_d_wt"])
        null_m.append(m["as_margin"])
    null_d.sort()
    null_m.sort()
    return {"n": len(null_d), "max_d_wt": null_d, "as_margin": null_m}


def _empirical_p(sorted_vals: List[int], x: int) -> Optional[float]:
    """One-sided empirical p-value: P(null >= x). With (1+n) correction."""
    if not sorted_vals:
        return None
    n_ge = len(sorted_vals) - bisect_left(sorted_vals, x)
    return (1 + n_ge) / (1 + len(sorted_vals))


def annotate_with_significance(rows: List[dict],
                               evidence: Dict[str, ReadEvidence],
                               classes: Dict[str, str]) -> Optional[dict]:
    """Adds the statistical-calibration columns to each row.

    Returns a calibration summary dict (or None if there is no null).
    `rows` is modified in place: each dict gains the keys
    max_d_wt, as_margin, p_as_margin, p_max_d, sig_noise.
    """
    null = build_null_distribution(evidence, classes)
    if null["n"] < MIN_NULL_READS:
        return None

    n_edited_sig = 0
    expected_fp = 0.0
    for row in rows:
        ev = evidence.get(row["read_id"])
        if ev is None:
            continue
        # TRUNCATED reads (regions identical in WT/EDIT) have margin ~0
        # by construction: the p-value is not comparable and is left empty.
        if classes.get(row["read_id"]) in NON_INFORMATIVE_CLASSES:
            row["max_d_wt"] = ""
            row["as_margin"] = ""
            row["p_as_margin"] = ""
            row["p_max_d"] = ""
            row["sig_noise"] = False
            continue
        m = read_noise_metrics(ev)
        p_m = _empirical_p(null["as_margin"], m["as_margin"])
        p_d = _empirical_p(null["max_d_wt"], m["max_d_wt"])
        row["max_d_wt"] = m["max_d_wt"]
        row["as_margin"] = m["as_margin"]
        row["p_as_margin"] = round(p_m, 5) if p_m is not None else ""
        row["p_max_d"] = round(p_d, 5) if p_d is not None else ""
        row["sig_noise"] = bool(p_m is not None and p_m < P_SIG)
        if classes.get(row["read_id"]) in EDITED_CLASSES:
            if row["sig_noise"]:
                n_edited_sig += 1
            if p_m is not None:
                expected_fp += p_m

    return {
        "n_null": null["n"],
        "n_edited_sig": n_edited_sig,
        "expected_fp": round(expected_fp, 2),
        "p_threshold": P_SIG,
    }
