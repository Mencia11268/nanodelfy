"""
Read classifier built from the two BAMs (vs WT and vs EDIT).

Classes:
  WT                  → intact wild-type allele
  DEL_EXACT           → precise deletion at the expected breakpoints (narrow ±tol)
  DEL_EXTENDED        → deletion larger than expected (extra NHEJ resection)
  DEL_TRUNCATED       → deletion smaller than expected (microhomology)
  DEL_WITH_INSERTION  → deletion + adjacent insertion at the junction (NHEJ with insert)
  INV                 → inversion of the fragment between breakpoints
  OTHER               → imprecise indels / aberrant NHEJ / non-informative reads

The four DEL_* subclasses are also grouped as "DEL_ANY" (total deletion
efficiency), and large edits (DEL_* + INV) as "EDITED_ANY". When the
per-guide microindel analysis is available, reads with a microindel and no
large deletion/inversion are reported as "MICROINDEL" and all edits
(DEL_* + INV + microindel) as "EDITED_TOTAL".

NHEJ parameterization:
  - breakpoint_tolerance (tol_exact): window to call an EXACT deletion
  - nhej_search_window (search_w):   window to recognize the event as an
                                     imprecise deletion (typically 500-1000 nt
                                     at each breakpoint). Anything outside
                                     this window is considered OTHER.
  - min_junction_insertion: minimum insertion size (nt) at the junction to
                            classify as DEL_WITH_INSERTION.
"""
from __future__ import annotations
from collections import Counter
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Tuple, Dict, Optional
import pandas as pd

from .filter_align import AlnRecord


# pysam CIGAR codes: 0=M 1=I 2=D 3=N 4=S 5=H 6=P 7== 8=X
CONSUMES_REF = {0, 2, 3, 7, 8}
CONSUMES_QUERY_NO_CLIP = {0, 1, 7, 8}


# Class labels and canonical order for reports
CLASS_ORDER = [
    "WT",
    "DEL_EXACT",
    "DEL_EXTENDED",
    "DEL_TRUNCATED",
    "DEL_WITH_INSERTION",
    "INV",
    "WT_PARTIAL",
    "WT_TRUNCATED",
    "EDIT_TRUNCATED",
    "AMBIGUOUS_TRUNCATED",
    "OTHER",
]
CLASS_DESC = {
    "WT":                  "Intact wild-type allele",
    "DEL_EXACT":           "Precise deletion at the expected breakpoints",
    "DEL_EXTENDED":        "Extended deletion (additional NHEJ resection)",
    "DEL_TRUNCATED":       "Deletion shorter than expected",
    "DEL_WITH_INSERTION":  "Deletion with insertion at the NHEJ junction",
    "INV":                 "Inversion of the fragment between breakpoints",
    "WT_PARTIAL":          "WT read spanning at least one breakpoint without deletion (informative)",
    "WT_TRUNCATED":        "Truncated read that prefers WT (not informative for editing)",
    "EDIT_TRUNCATED":      "Truncated read that prefers EDIT",
    "AMBIGUOUS_TRUNCATED": "Truncated read in a region identical in WT/EDIT (not informative)",
    "OTHER":               "Imprecise indels / not informative",
}
DEL_CLASSES = {"DEL_EXACT", "DEL_EXTENDED", "DEL_TRUNCATED", "DEL_WITH_INSERTION"}
EDITED_CLASSES = DEL_CLASSES | {"INV"}
WT_CLASSES = {"WT", "WT_PARTIAL"}
# TRUNCATED and AMBIGUOUS_TRUNCATED classes are excluded from the informative denominator
NON_INFORMATIVE_CLASSES = {"WT_TRUNCATED", "EDIT_TRUNCATED", "AMBIGUOUS_TRUNCATED"}


@dataclass
class Params:
    deletion_start: int            # 1-based, inclusive
    deletion_end: int              # 1-based, inclusive
    wt_length: int
    breakpoint_tolerance: int = 20
    min_sv_deletion: int = 1500
    min_edit_ref_coverage: float = 0.90
    min_mapq: int = 20
    # Length window for "WT-like" reads (1-based, on the read):
    # None → derived from the amplicon size in __post_init__ (±4 %).
    wt_min: Optional[int] = None
    wt_max: Optional[int] = None
    # NHEJ — additional parameters
    nhej_search_window: int = 500          # search window around each breakpoint
    min_junction_insertion: int = 5        # >= 5 nt inserted → DEL_WITH_INSERTION
    min_total_indel_for_junction: int = 3  # adjacent I+D must add up to at least this
    # R3EB_B patch: WT amplicon sequence (uppercase) to reconstruct deletion
    # junctions from soft-clipped tails. If None, this source of evidence
    # stays disabled (previous behaviour).
    wt_seq: Optional[str] = None
    # Statistical layer: calibrate noise with the sample's WT reads
    # (adds empirical p-values; does not alter the classification).
    calibration: bool = True

    def __post_init__(self):
        # WT window: if not specified, derived from the amplicon (±4 %).
        # For small deletions the window is only indicative: it just
        # separates full-WT-length reads from the rest.
        if self.wt_min is None:
            self.wt_min = round(self.wt_length * 0.96)
        if self.wt_max is None:
            self.wt_max = round(self.wt_length * 1.04)


@dataclass
class ReadEvidence:
    read_id: str
    length: int = 0
    wt_alns: List[AlnRecord] = field(default_factory=list)
    edit_alns: List[AlnRecord] = field(default_factory=list)


# ---------- CIGAR utilities -------------------------------------------------

def aligned_query_fraction(aln) -> float:
    if not aln.cigartuples:
        return 0.0
    q_aln = sum(l for op, l in aln.cigartuples if op in CONSUMES_QUERY_NO_CLIP)
    q_tot = aln.infer_read_length() or 1
    return q_aln / q_tot


def alignment_score(aln) -> int:
    try:
        return aln.get_tag("AS")
    except KeyError:
        return 0


def best_primary(alns):
    prim = [a for a in alns if not a.is_secondary and not a.is_supplementary]
    return max(prim, key=alignment_score) if prim else None


def find_large_deletions(aln, min_len: int) -> List[Tuple[int, int, int]]:
    """Returns [(ref_start, ref_end, length)] for each D >= min_len."""
    out = []
    ref = aln.reference_start
    for op, length in (aln.cigartuples or []):
        if op == 2 and length >= min_len:
            out.append((ref, ref + length, length))
        if op in CONSUMES_REF:
            ref += length
    return out


def find_junction_events(aln, min_d: int) -> List[dict]:
    """
    Searches the CIGAR for compound events centered on a large D.
    Returns, for each D >= min_d found:
        {
          'd_start', 'd_end', 'd_len':   deletion coordinates and length
          'ins_5p':  insertion immediately 5' of the D (may be 0)
          'ins_3p':  insertion immediately 3' of the D
          'ins_total': sum of adjacent insertions
        }
    "Adjacent" means separated only by operations that consume neither
    query nor ref (P, H) or by short matches of up to 5 nt — we capture the
    typical NHEJ case where I and D appear glued or nearly glued in the CIGAR.
    """
    if not aln.cigartuples:
        return []
    cig = aln.cigartuples

    # Pre-compute reference and query positions for each operation
    ref_positions = []   # ref start of each op
    qry_positions = []   # query start
    ref = aln.reference_start
    qry = 0
    for op, length in cig:
        ref_positions.append(ref)
        qry_positions.append(qry)
        if op in CONSUMES_REF:
            ref += length
        if op in CONSUMES_QUERY_NO_CLIP or op in (4, 1):
            qry += length

    out = []
    near_match_limit = 5  # an M <= 5 nt between I and D counts as "glued"

    for i, (op, length) in enumerate(cig):
        if op != 2 or length < min_d:
            continue
        d_start = ref_positions[i]
        d_end = d_start + length

        # Look for an insertion immediately 5' (looking backwards)
        ins_5p = 0
        j = i - 1
        while j >= 0:
            op_j, len_j = cig[j]
            if op_j == 1:
                ins_5p += len_j
                j -= 1
            elif op_j in (0, 7, 8) and len_j <= near_match_limit:
                j -= 1  # short match: keep looking
            else:
                break

        # Look for an insertion immediately 3'
        ins_3p = 0
        j = i + 1
        while j < len(cig):
            op_j, len_j = cig[j]
            if op_j == 1:
                ins_3p += len_j
                j += 1
            elif op_j in (0, 7, 8) and len_j <= near_match_limit:
                j += 1
            else:
                break

        out.append({
            "d_start": d_start, "d_end": d_end, "d_len": length,
            "ins_5p": ins_5p, "ins_3p": ins_3p,
            "ins_total": ins_5p + ins_3p,
        })
    return out


# ---------- evidence collection ---------------------------------------------

def collect_evidence_from_records(wt_records: List[AlnRecord],
                                  edit_records: List[AlnRecord]) -> Dict[str, ReadEvidence]:
    """Builds the evidence dictionary from the AlnRecord lists returned by
    align_minimap2 (does not need to read BAMs)."""
    ev: Dict[str, ReadEvidence] = {}
    for records, attr in [(wt_records, "wt_alns"), (edit_records, "edit_alns")]:
        for aln in records:
            rec = ev.setdefault(aln.query_name, ReadEvidence(aln.query_name))
            if aln.query_length and not rec.length:
                rec.length = aln.query_length
            if not aln.is_unmapped:
                getattr(rec, attr).append(aln)
    return ev


# ---------- classification rules --------------------------------------------

def _flank_losses(ops, lo: int, hi: int, wt_seq: str, junc: int,
                   side: str) -> int:
    """Bases truly lost to a homopolymer in the junction flank.

    Nanopore homopolymer noise (a reference AAA read as AA) leaves
    unread bases in the flank; the aligner compensates that shift by
    placing ghost bases at the edge of the junction insertion. How many
    bases were lost this way in the flank indicates how many
    compensation bases may be trimmed from the edge of the insertion.

    The loss is measured on the read SEQUENCE (how many bases of the
    homopolymer it keeps between the D and the junction), not on the
    length of the CIGAR D ops: the aligner can shift the junction by a
    few bases and inflate or displace the Ds. In addition, the expected
    bases are anchored to the theoretical junction (``junc``): if the
    homopolymer crosses the junction, the part falling inside the
    deletion does not count as flank loss.
    """
    if not wt_seq:
        return 0
    q = "".join(o[3] for o in ops if o[3])
    # query position where the flank starts (after the junction)
    if side == "5":
        q_j = sum(len(o[3]) for o in ops if o[1] < hi)
    else:
        q_j = sum(len(o[3]) for o in ops if o[1] < lo)

    def _run_at_end(s: str, b: str) -> int:
        k = 0
        while k < len(s) and s[len(s) - 1 - k] == b:
            k += 1
        return k

    def _run_at_start(s: str, b: str) -> int:
        k = 0
        while k < len(s) and s[k] == b:
            k += 1
        return k

    total, seen, q_d = 0, set(), 0
    for op, rpos, length, qs in ops:
        if op != "D" or not (lo <= rpos < hi) or not (1 <= length <= 2):
            q_d += len(qs)
            continue
        # maximal homopolymer (>= 3) touching the deleted segment
        best_run = None
        for j in range(max(0, rpos - 1),
                       min(len(wt_seq), rpos + length + 1)):
            b = wt_seq[j]
            rs = j
            while rs > 0 and wt_seq[rs - 1] == b:
                rs -= 1
            re_ = j + 1
            while re_ < len(wt_seq) and wt_seq[re_] == b:
                re_ += 1
            if re_ - rs >= 3 and (best_run is None
                                  or re_ - rs > best_run[2] - best_run[1]):
                best_run = (b, rs, re_)
        q_d += len(qs)
        if best_run is None:
            continue
        b, rs, re_ = best_run
        if (rs, re_) in seen:
            continue
        seen.add((rs, re_))
        # bases of the homopolymer that must remain in the read flank
        if side == "5":
            expected = min(re_, junc) - rs
        else:
            expected = re_ - max(rs, junc)
        if expected < 3:
            continue
        # bases the read truly keeps in the homopolymer
        if side == "5":
            trail = _run_at_end(q[:q_d], b)
            lead = _run_at_start(q[q_d:q_j], b) if q_d < q_j else 0
        else:
            trail = _run_at_end(q[q_j:q_d], b) if q_j < q_d else 0
            lead = _run_at_start(q[q_d:], b)
        lost = expected - (trail + lead)
        if lost > 0:
            total += min(lost, 3)
    return min(total, 3)


def _trim_templated_edges(ins: str, region: str, losses5: int = 0,
                           losses3: int = 0, max_edge: int = 3,
                           min_core: int = 12) -> str:
    """Trims compensation bases at the edges of a junction insertion.

    Templated insertions (copies of the deleted region) sometimes come
    with 1-2 extra bases at one edge: when Nanopore homopolymer noise
    makes the read lose bases in the flank (a reference AAA read as AA),
    the aligner compensates the shift by dragging ghost bases to the
    edge of the insertion anchored inside the deletion.

    The criterion is the base balance: edge bases are only trimmed if
    the read lost that same number of bases in a flank homopolymer
    (losses5/losses3) and the remaining core is still a copy of the
    deleted region. Without that evidence, the extra edge bases are
    considered a real insertion and are kept even if the copy alone
    aligns better. Non-templated insertions (not matching the region)
    are left untouched.
    """
    n = len(ins)
    if n < min_core or not region:
        return ins

    def _best_mm(core: str):
        """Mismatches of the best alignment of core within the region.

        None if core is short or does not match (above the threshold).
        """
        L = len(core)
        if L < min_core:
            return None
        mm_max = max(1, round(0.15 * L))
        best = None
        for p in range(len(region) - L + 1):
            mm = 0
            for a, b in zip(region[p:p + L], core):
                if a != b:
                    mm += 1
                    if mm > mm_max:
                        break
            if mm <= mm_max and (best is None or mm < best):
                best = mm
                if best == 0:
                    break
        return best

    # base balance: how many compensation bases the flank loss explains;
    # 0 for the insertion as is
    candidates = []            # (balance, mismatches, trim, core)
    for k in range(0, max_edge + 1):
        for k5 in range(0, k + 1):
            k3 = k - k5
            core = ins[k5:n - k3] if k3 else ins[k5:]
            mm = _best_mm(core)
            if mm is None:
                continue
            balance = abs(k5 - losses5) + abs(k3 - losses3)
            candidates.append((balance, mm, k, core))
    if not candidates:
        return ins              # nothing templated: insertion left intact
    # balance rules (only trimmed with compensation evidence); then fewer
    # mismatches; on ties, the minimal trim
    candidates.sort(key=lambda c: c[:3])
    return candidates[0][3]


def _junction_pattern(aln, d_start: int, d_end: int, wt_seq: str,
                      flank: int = 30, tol: int = 10,
                      theo_start: int = None, theo_end: int = None):
    """OBSERVED pattern of the junction of a large deletion (for the web).

    Walks the CIGAR of the primary alignment against WT, finds the main
    D matching [d_start, d_end) (±tol) and expands the "junction
    cluster": adjacent Ds and short Ms with mismatches against the
    reference (this is how the aligner represents NHEJ insertions glued
    to the junction: the insertion anchors inside the deletion, leaving
    the main D shorter).

    Returns None if the alignment does not contain the full deletion, or
    a tuple:
        (c_start, c_end, junction_insertion, flanks)
    - c_start/c_end: reference interval of the cluster (the bar).
    - junction_insertion: read bases inserted at the junction (blue).
    - flanks: D/I events in the flanks (>= 3 nt, noise filtered), as
      (op, rel_rounded_to_5, length) with rel relative to c_start.
    """
    if aln is None or not aln.cigartuples or not aln.query_sequence:
        return None
    q = aln.query_sequence
    ops = []                     # (op, rpos, length, qseq)
    ref, qpos = aln.reference_start, 0
    for op, length in aln.cigartuples:
        if op in (0, 7, 8):
            ops.append(("M", ref, length, q[qpos:qpos + length]))
            ref += length
            qpos += length
        elif op == 1:
            ops.append(("I", ref, length, q[qpos:qpos + length]))
            qpos += length
        elif op == 2:
            ops.append(("D", ref, length, ""))
            ref += length
        elif op == 3:
            ops.append(("N", ref, length, ""))
            ref += length
        elif op == 4:
            qpos += length

    main_i = None
    for i, (op, rpos, length, _qs) in enumerate(ops):
        if (op == "D" and abs(rpos - d_start) <= tol
                and abs(rpos + length - d_end) <= tol):
            main_i = i
            break
    if main_i is None:
        return None

    def _is_insertion_m(i: int) -> bool:
        """Short M with mismatches vs the reference: junction insertion."""
        op, rpos, length, qs = ops[i]
        rs = wt_seq[rpos:rpos + length] if wt_seq else ""
        return bool(qs) and length <= 30 and rs and qs != rs

    # expand the cluster on both sides (limited to ±60 nt of the junction)
    lo = main_i
    while lo - 1 >= 0 and ops[lo - 1][1] >= d_start - 60 and (
            ops[lo - 1][0] in ("D", "I", "N") or _is_insertion_m(lo - 1)):
        lo -= 1
    hi = main_i
    while hi + 1 < len(ops) and ops[hi + 1][1] <= d_end + 60 and (
            ops[hi + 1][0] in ("D", "I", "N") or _is_insertion_m(hi + 1)):
        hi += 1

    c_start = ops[lo][1]
    last_op, last_pos, last_len = ops[hi][0], ops[hi][1], ops[hi][2]
    c_end = last_pos + (last_len if last_op != "I" else 0)

    junction_insertion = "".join(
        qs for op, rpos, length, qs in ops[lo:hi + 1]
        if op == "I" or (op == "M" and qs != wt_seq[rpos:rpos + length]))

    # Short MATCHED M between the cluster and a flank deletion (read
    # structure D-M-D): the aligner anchors those read bases on the
    # reference, but at a junction between two deletions they are
    # indistinguishable from an NHEJ insertion (the read sequence is the
    # same). They are absorbed into the junction insertion (blue).
    ins_from_m = False
    while (lo - 2 >= 0 and wt_seq
           and ops[lo - 1][0] == "M" and ops[lo - 1][2] <= 10
           and ops[lo - 2][0] == "D" and ops[lo - 2][2] >= 3
           and ops[lo - 1][1] + ops[lo - 1][2] == c_start
           and ops[lo - 2][1] >= d_start - 60
           and ops[lo - 1][3] == wt_seq[ops[lo - 1][1]:
                                         ops[lo - 1][1] + ops[lo - 1][2]]):
        junction_insertion = ops[lo - 1][3] + junction_insertion
        c_start = ops[lo - 1][1]
        lo -= 1
        ins_from_m = True

    # 3'-most placement of the D|insertion boundary (bases that could be
    # attributed to the insertion or kept on the 5' flank stay on the 5'
    # side, as in the microindel alignments): while the first base of the
    # absorbed insertion equals the first base of the flank deletion, the
    # read is identical with that base kept and both the flank deletion
    # and the bar shifted one base to the right.
    flank_d_new_start = None
    if ins_from_m and junction_insertion:
        d_s = ops[lo - 1][1]
        while (c_start < c_end and junction_insertion
               and wt_seq[d_s] == junction_insertion[0]):
            junction_insertion = junction_insertion[1:]
            c_start += 1
            d_s += 1
        flank_d_new_start = d_s

    # compensation bases at the edges of a templated insertion: if the
    # insertion core is a copy of the deleted region, the extra edge
    # bases (homopolymer noise shifting the aligner anchor) are not real
    # insertions and are trimmed
    if wt_seq:
        junc5 = min(d_start, theo_start) if theo_start is not None else d_start
        junc3 = max(d_end, theo_end) if theo_end is not None else d_end
        junction_insertion = _trim_templated_edges(
            junction_insertion, wt_seq[c_start:c_end],
            losses5=_flank_losses(ops, c_start - 12, c_start, wt_seq,
                                   junc5, "5"),
            losses3=_flank_losses(ops, c_end, c_end + 12, wt_seq,
                                  junc3, "3"))

    # 3'-most placement of the junction. When the exact position of the
    # deletion is ambiguous (microhomology: the read sequence is identical
    # with the cluster shifted), the aligner leaves it at the 5'-most
    # possible position. The cluster is shifted right while the read is
    # unchanged, so the ambiguous bases stay on the 5' side of the
    # deletion (kept in the flank) and the bar is drawn as close as
    # possible to the downstream cut. A junction insertion shifts with
    # the cluster only if it can absorb the moved base (its first base
    # equals the base leaving the flank3).
    if wt_seq:
        while (c_start < c_end and c_end < len(wt_seq)
               and wt_seq[c_start] == wt_seq[c_end]
               and (not junction_insertion
                    or junction_insertion[0] == wt_seq[c_end])):
            if junction_insertion:
                junction_insertion = (junction_insertion[1:]
                                      + junction_insertion[0])
            c_start += 1
            c_end += 1

    flanks = []
    for i, (op, rpos, length, qs) in enumerate(ops):
        if lo <= i <= hi:
            continue          # ops of the junction cluster itself
        if op not in ("D", "I"):
            continue
        if flank_d_new_start is not None and i == lo - 1:
            rpos = flank_d_new_start   # 3'-most placement (see above)
        in_5p = c_start - flank <= rpos < c_start
        in_3p = c_end <= rpos <= c_end + flank
        if length >= 3 and (in_5p or in_3p):
            flanks.append((op, rpos - c_start, length,
                           qs if op == "I" else ""))
    return (c_start, c_end, junction_insertion, tuple(flanks))


def is_inversion(ev: ReadEvidence, p: Params) -> Tuple[bool, dict]:
    """Detects inversion of the fragment [ds, de] (split-read or internal aln)."""
    ds = p.deletion_start - 1
    de = p.deletion_end
    tol = p.breakpoint_tolerance

    wt = [a for a in ev.wt_alns if not a.is_secondary]

    # ---- Heuristic A: canonical split-read
    if len(wt) >= 2:
        forward = [a for a in wt if not a.is_reverse]
        reverse = [a for a in wt if a.is_reverse]
        if forward and reverse:
            fwd_spans = [(a.reference_start, a.reference_end) for a in forward]
            rev_spans = [(a.reference_start, a.reference_end) for a in reverse]
            flanks_ok = any(s < ds + tol for s, _ in fwd_spans) and \
                        any(e > de - tol for _, e in fwd_spans)
            inv_inside = any(
                (s < ds + tol and e > de - tol) or
                (s >= ds - tol and e <= de + tol)
                for s, e in rev_spans
            )
            if flanks_ok and inv_inside:
                return True, {
                    "rule": "INV_split_read",
                    "fwd_segments": len(forward),
                    "rev_segments": len(reverse),
                    "rev_spans": ";".join(f"{s}-{e}" for s, e in rev_spans),
                }

    # ---- Heuristic B: WT-length read aligned only to the internal region
    if p.wt_min <= ev.length <= p.wt_max:
        wt_prim = best_primary(ev.wt_alns)
        edit_prim = best_primary(ev.edit_alns)
        if wt_prim is not None and (wt_prim.mapping_quality or 0) >= p.min_mapq:
            rs, re_ = wt_prim.reference_start, wt_prim.reference_end
            inside_inv_region = (rs >= ds - tol and re_ <= de + tol)
            edit_ref_len = p.wt_length - (de - ds)
            edit_cov = ((edit_prim.reference_length or 0) / max(edit_ref_len, 1)
                        if edit_prim else 0.0)
            if inside_inv_region and edit_cov < p.min_edit_ref_coverage:
                return True, {
                    "rule": "INV_internal_only",
                    "wt_aln_span": f"{rs}-{re_}",
                    "edit_cov": round(edit_cov, 3),
                }

    return False, {}


# ---------- Direct junction search (small deletions) ------------------------
#
# Problem: in small deletions (~120 nt) the WT and EDIT references are nearly
# identical, the EDIT-WT score margin is comparable to sequencing noise, and
# the EDIT-alignment fallback barely fires. The deletion junction (5' flank
# immediately followed by the 3' flank) is a signal INDEPENDENT of the
# deletion size: it only exists in edited reads. We search for it directly in
# the read sequence with exact seeds + flank identity verification.

_JUNCTION_FLANK = 25      # nt of flank on each side of the junction
_JUNCTION_SEED_K = 8      # length of the exact seeds
_JUNCTION_MH_MAX = 10     # maximum microhomology tolerated (nt)
_JUNCTION_MIN_ID = 0.60   # minimum flank vs read identity


def _find_junction_in_seq(seq: str, flank5: str, flank3: str, slack: int,
                          k: int = _JUNCTION_SEED_K,
                          flank: int = _JUNCTION_FLANK) -> Optional[int]:
    """Searches for the junction (flank5 followed by flank3) in a sequence.

    Returns the observed separation between flanks (NHEJ insertion, 0 if
    exact junction, negative if microhomology) or None if there is no
    junction.
    """
    # Seeds: two per flank, glued to the junction.
    # (seed, distance from the seed start to the junction)
    #   5' side: the junction is AFTER the end of the seed
    #   3' side: the junction is BEFORE the start of the seed
    seeds5 = [(flank5[-2 * k:-k], 2 * k), (flank5[-k:], k)]
    seeds3 = [(flank3[:k], 0), (flank3[k:2 * k], -k)]

    # k-mer index of the sequence
    idx: Dict[str, List[int]] = {}
    for i in range(0, len(seq) - k + 1):
        idx.setdefault(seq[i:i + k], []).append(i)

    def _identity(a: str, b: str) -> float:
        return sum(x == y for x, y in zip(a, b)) / max(len(b), 1)

    for s5, dist5 in seeds5:
        for hit5 in idx.get(s5, ()):
            junction5 = hit5 + dist5        # junction position (5' side)
            for s3, dist3 in seeds3:
                for hit3 in idx.get(s3, ()):
                    junction3 = hit3 + dist3  # junction position (3' side)
                    gap = junction3 - junction5
                    if not (-_JUNCTION_MH_MAX <= gap <= slack):
                        continue
                    # Identity verification of both flanks
                    seg5 = seq[junction5 - flank:junction5]
                    seg3 = seq[junction3:junction3 + flank]
                    if len(seg5) < flank or len(seg3) < flank:
                        continue
                    if _identity(seg5, flank5) < _JUNCTION_MIN_ID:
                        continue
                    if _identity(seg3, flank3) < _JUNCTION_MIN_ID:
                        continue
                    return gap
    return None


def _infer_deletion_from_junction_search(ev: ReadEvidence, p: Params,
                                         flank: int = _JUNCTION_FLANK
                                         ) -> Optional[dict]:
    """Fourth source of evidence: the expected junction (flank5+flank3) is
    literally present in the read sequence.

    Exact 8-nt seeds are searched on both sides of the junction and the
    distance between flanks is checked for consistency with the expected
    deletion (0-slack, tolerating NHEJ insertions and short microhomology).
    An event here has ASSUMED breakpoints (= expected), like the
    EDIT-alignment fallback, but does not depend on minimap2 resolving
    the read well.

    SPECIFICITY: if the junction already exists natively in the WT amplicon
    (e.g. flanks inside composite repeats such as FRT sites, which are
    pseudopalindromes), the signal is not evidence of editing and the search
    is disabled for the whole amplicon.
    """
    if not p.wt_seq:
        return None
    ds = p.deletion_start - 1
    de = p.deletion_end
    expected_del = de - ds
    k = _JUNCTION_SEED_K
    if expected_del <= 4 * k:      # tiny deletion: the flanks would overlap
        return None

    flank5 = p.wt_seq[max(0, ds - flank):ds]
    flank3 = p.wt_seq[de:de + flank]
    if len(flank5) < flank or len(flank3) < flank:
        return None

    # Flank separation margin: 0 = exact junction; positive values = NHEJ
    # insertion; negative = microhomology. It must stay well below the
    # expected size (otherwise it is a normal WT read: its flanks are
    # `expected_del` apart).
    slack = min(50, expected_del - 4 * k)

    # Specificity check (cached per Params): does the junction exist in
    # the WT itself? In intact WT the flanks are `expected_del` apart; a
    # hit with a small gap can only come from internal repeats → disable.
    specific = getattr(p, "_junction_specific", None)
    if specific is None:
        native = _find_junction_in_seq(p.wt_seq, flank5, flank3, slack,
                                      k=k, flank=flank)
        specific = native is None
        p._junction_specific = specific   # type: ignore[attr-defined]
    if not specific:
        return None

    # Read sequence (reference orientation) of the primary alignment;
    # the same for WT and EDIT.
    prim = best_primary(ev.wt_alns) or best_primary(ev.edit_alns)
    seq = prim.query_sequence if prim is not None else None
    if not seq:
        return None

    gap = _find_junction_in_seq(seq, flank5, flank3, slack, k=k, flank=flank)
    if gap is None:
        return None
    ins = max(0, gap)
    return {
        "d_start": ds, "d_end": de, "d_len": expected_del,
        "ins_5p": 0, "ins_3p": ins, "ins_total": ins,
        "source": "junction_search",
        "junction_ins": ins,
    }


def _infer_deletion_from_edit_alignment(ev: ReadEvidence, p: Params) -> Optional[dict]:
    """
    Third source of evidence: alignment against REF_EDIT.

    When minimap2 fails to resolve the read into two segments against
    REF_WT (leaving one big soft-clip in a single alignment), it usually
    still aligns the full read against REF_EDIT (shorter). If the read
    covers the edited reference well and the WT alignment is clearly
    worse, we can assert it is a deletion.

    In that case the breakpoints are assumed to be the expected ones (no
    further resolution, but enough to classify the read), and the junction
    insertion is estimated from the excess query length relative to the
    covered stretch of the edited reference.
    """
    edit = best_primary(ev.edit_alns)
    if edit is None or (edit.mapping_quality or 0) < p.min_mapq:
        return None

    edit_ref_len = p.wt_length - (p.deletion_end - (p.deletion_start - 1))
    cov = (edit.reference_length or 0) / max(edit_ref_len, 1)
    if cov < p.min_edit_ref_coverage:
        return None

    # The WT alignment must be clearly worse (AS edit > AS wt)
    wt_prim = best_primary(ev.wt_alns)
    as_edit = alignment_score(edit)
    as_wt = alignment_score(wt_prim) if wt_prim is not None else 0
    if as_edit <= as_wt * 1.1:
        return None  # comparable alignments → probably not a clear DEL

    ds = p.deletion_start - 1
    de = p.deletion_end
    expected_del = de - ds

    # Alignment statistics against EDIT
    n_insert = sum(l for op, l in (edit.cigartuples or []) if op == 1)
    n_del_total = sum(l for op, l in (edit.cigartuples or []) if op == 2)
    # Internal "large" D = deletion excess beyond the expected one
    big_internal_d = sum(l for op, l in (edit.cigartuples or [])
                         if op == 2 and l >= 30)
    # 5' and 3' soft-clips of the alignment against EDIT (they indicate
    # sequence loss at the ends of the edited product)
    cig = edit.cigartuples or []
    soft_5p = cig[0][1] if cig and cig[0][0] == 4 else 0
    soft_3p = cig[-1][1] if cig and cig[-1][0] == 4 else 0

    # Edit-reference bases "missing" (large Ds + uncovered ends)
    missing_edit = (edit_ref_len - (edit.reference_length or 0)) + big_internal_d
    # Net indels (small insert - del, not counting the large D already
    # counted as deletion extension)
    small_indel_net = n_insert - (n_del_total - big_internal_d)

    # If the deletion was more extensive (missing_edit > tol): DEL_EXTENDED
    # If the read is longer than the expected edit and there is NO missing_edit:
    #    → it may be DEL_WITH_INSERTION (small insert)
    #    → or DEL_TRUNCATED (insert > ~50 nt, deletion shortened by microhomology)
    # We decide d_len and ins separately:
    # Default threshold: typical NHEJ insertions <= 100 nt. Above that it
    # is more naturally interpreted as a shortened deletion (extended
    # microhomology) than as an insertion.
    INS_VS_TRUNC_THRESHOLD = 100

    if missing_edit > p.breakpoint_tolerance:
        d_len_obs = expected_del + missing_edit
        ins_obs = 0
    elif small_indel_net > INS_VS_TRUNC_THRESHOLD:
        # Very large insert → more plausible that the deletion was shorter
        d_len_obs = expected_del - small_indel_net
        ins_obs = 0
    elif small_indel_net >= p.min_junction_insertion:
        # Small-to-moderate insert at the junction (1-100 nt) → DEL_WITH_INSERTION
        d_len_obs = expected_del
        ins_obs = small_indel_net
    else:
        d_len_obs = expected_del
        ins_obs = 0

    return {
        "d_start": ds, "d_end": de,
        "d_len": d_len_obs,
        "ins_5p": 0, "ins_3p": ins_obs,
        "ins_total": ins_obs,
        "missing_edit": max(0, missing_edit),
        "big_internal_d": big_internal_d,
        "small_indel_net": small_indel_net,
        "soft_5p": soft_5p, "soft_3p": soft_3p,
        "source": "edit_alignment",
        "edit_cov": round(cov, 3),
    }


# ---------- R3EB_B patch: junctions reconstructed from soft-clips ----------
#
# Problem: when the deletion leaves a short flank at one end of the
# product (e.g. R3EB_B: junction 1145|3068 leaves only ~49 nt after the
# junction), minimap2 cannot re-align that short flank even as a
# supplementary alignment (no SA is produced). The read stays as a
# primary alignment of the 5' part with a 3' soft-clip, with no large D
# in the CIGAR, and since the aligned part is identical in WT and EDIT
# (AS_wt == AS_edit) it fell into AMBIGUOUS_TRUNCATED.
#
# Solution: if the primary alignment against WT ends (or starts) near an
# expected breakpoint and the soft-clipped tail (>= 25 nt) fits the
# reference beyond the OTHER breakpoint (a jump of >= min_sv_deletion nt),
# we reconstruct the junction: the observed deletion goes from the end
# of the aligned block to the position where the tail fits.

def _kmer_index(ref_seq: str, k: int = 8) -> Dict[str, List[int]]:
    """k-mer index of the WT reference (small amplicon: trivial cost)."""
    from collections import defaultdict
    idx: Dict[str, List[int]] = defaultdict(list)
    for i in range(len(ref_seq) - k + 1):
        idx[ref_seq[i:i + k]].append(i)
    return dict(idx)


def _place_seq_in_ref(seq: str, ref_seq: str, kmer_idx: Dict[str, List[int]],
                      k: int = 8) -> Optional[Tuple[int, int]]:
    """Places `seq` (>= 25 nt) on the reference using a k-mer index + edit
    distance (DP). Returns (start_position, errors) of the best prefix
    match, or None if there is no reliable match.

    Placing the PREFIX of the sequence is enough to pin the junction: in
    3' soft-clipped tails the junction is right at the start of the tail.
    """
    if len(seq) < 25 or not ref_seq:
        return None
    best = None
    for L in sorted({len(seq), min(len(seq), 45), 30, 25}, reverse=True):
        if L < 25 or L > len(seq):
            continue
        prefix = seq[:L]
        cand: Dict[int, int] = {}
        for off in (2, 8, 15, 22, 30):
            if off + k > L:
                break
            for pos in kmer_idx.get(prefix[off:off + k], []):
                start = pos - off
                if start < 0 or start + L > len(ref_seq):
                    continue
                cand[start] = cand.get(start, 0) + 1
        if not cand:
            continue
        # Edit-distance DP over the 20 best candidates
        for start, votes in sorted(cand.items(), key=lambda x: -x[1])[:20]:
            if votes < 2 and len(cand) > 3:
                continue
            prev = list(range(L + 1))
            for i in range(1, L + 1):
                cur = [i] + [0] * L
                for j in range(1, L + 1):
                    cur[j] = min(prev[j] + 1, cur[j - 1] + 1,
                                 prev[j - 1] + (prefix[i - 1] != ref_seq[start + j - 1]))
                prev = cur
            d = prev[L]
            thr = max(6, int(0.2 * L))
            if d <= thr and (best is None or d < best[1]):
                best = (start, d)
        if best is not None:
            break
    return best


def _infer_deletion_from_softclip(ev: ReadEvidence, p: Params) -> List[dict]:
    """Reconstructs deletion junctions from soft-clips of the primary
    alignment against WT. Returns 0, 1 or 2 events (3' tail and/or 5' head).

    Requirements to accept the junction:
      - soft-clipped tail/head of >= 25 nt;
      - the implicit reference jump >= min_sv_deletion nt;
      - (the NHEJ window check around the expected breakpoints is applied
         by classify_deletion, as for cigar_D and split_read).
    """
    if not p.wt_seq:
        return []
    wt = best_primary(ev.wt_alns)
    if wt is None or wt.is_unmapped or (wt.mapping_quality or 0) < p.min_mapq:
        return []
    if not wt.cigartuples or wt.query_sequence is None:
        return []
    ref_seq = p.wt_seq
    kmer_idx = getattr(p, "_kmer_idx", None)
    if kmer_idx is None:
        kmer_idx = _kmer_index(ref_seq)
        try:
            object.__setattr__(p, "_kmer_idx", kmer_idx)
        except AttributeError:
            pass

    out: List[dict] = []
    cig = wt.cigartuples

    # --- 3' soft-clipped tail: the read continues in the reference after
    #     the aligned block (a forward jump = deletion) ---
    clip3 = cig[-1][1] if cig and cig[-1][0] == 4 else 0
    if clip3 >= 25:
        tail = wt.query_sequence[wt.query_alignment_end:]
        if len(tail) >= 25:
            m = _place_seq_in_ref(tail, ref_seq, kmer_idx)
            if m is not None:
                d_start = wt.reference_end          # end of the aligned block
                d_end = m[0]                        # start of the tail in ref
                if d_end - d_start >= p.min_sv_deletion:
                    out.append({
                        "d_start": d_start, "d_end": d_end,
                        "d_len": d_end - d_start,
                        "ins_5p": 0, "ins_3p": 0, "ins_total": 0,
                        "source": "softclip_junction",
                        "tail_errors": m[1],
                    })

    # --- 5' soft-clipped head: the read starts BEFORE the aligned block
    #     and jumps forward (deletion between head and block) ---
    clip5 = cig[0][1] if cig and cig[0][0] == 4 else 0
    if clip5 >= 25:
        head = wt.query_sequence[:wt.query_alignment_start]
        if len(head) >= 25:
            # The junction is at the END of the head: we anchor exactly
            # the last 25 nt of the head on the reference.
            suffix = head[-25:]
            m = _place_seq_in_ref(suffix, ref_seq, kmer_idx)
            if m is not None:
                # The head ends at ref m[0]+25; the deletion goes from
                # there to the start of the aligned block.
                d_start = m[0] + len(suffix)
                d_end = wt.reference_start
                if d_end - d_start >= p.min_sv_deletion:
                    out.append({
                        "d_start": d_start, "d_end": d_end,
                        "d_len": d_end - d_start,
                        "ins_5p": 0, "ins_3p": 0, "ins_total": 0,
                        "source": "softclip_junction",
                        "tail_errors": m[1],
                    })
    return out


def _infer_deletion_from_split(ev: ReadEvidence, p: Params) -> Optional[dict]:
    """
    When minimap2 aligns the read in two segments (5' and 3') of the same
    strand, we infer the deletion from:
      - the reference gap between the end of the 5' and the start of the 3' = D
      - the query gap between the segments:
            > 0  → there is an insertion between the flanks (NHEJ with insert)
            < 0  → microhomology (flank overlap)
    Returns a dict like find_junction_events() or None.
    """
    alns = [a for a in ev.wt_alns
            if not a.is_secondary and not a.is_unmapped]
    if len(alns) < 2:
        return None

    # Keep the majority strand to avoid confusing it with an inversion
    fwd = [a for a in alns if not a.is_reverse]
    rev = [a for a in alns if a.is_reverse]
    group = fwd if len(fwd) >= len(rev) else rev
    if len(group) < 2:
        return None
    is_rev_group = group[0].is_reverse

    # For the forward strand, sort by query_start; for reverse, backwards.
    # This way left = 5' flank of the read, right = 3' flank of the read.
    group_sorted = sorted(
        group,
        key=lambda a: a.query_alignment_start,
        reverse=is_rev_group,
    )
    left, right = group_sorted[0], group_sorted[-1]
    if left is right:
        return None

    # In the reference, the contiguous segments of the read are separated
    # by the deletion gap. If the strand is reverse, the reference position
    # of 'left' (5' of the read) is the highest one.
    if is_rev_group:
        d_start = right.reference_end
        d_end = left.reference_start
    else:
        d_start = left.reference_end
        d_end = right.reference_start
    if d_end <= d_start:
        return None
    d_len = d_end - d_start

    query_gap = right.query_alignment_start - left.query_alignment_end
    ins_total = max(0, query_gap)

    # --- Ambiguity from query overlap (repetition in the reference) ---
    # If the two alignments claim the same read nt (query overlap > 0),
    # the exact junction position is AMBIGUOUS: several positions j in
    # [rqs, lqe] produce the SAME read sequence (typical of cuts inside
    # repeats, e.g. FRTs). Among the equivalent interpretations we choose
    # the expected junction [ds, de) when it is one of the valid ones;
    # otherwise the observed one is kept. (Forward group only: the reverse
    # geometry of a standard junction never reaches this inference.)
    ds = p.deletion_start - 1
    de = p.deletion_end
    overlap = -query_gap if query_gap < 0 else 0
    snapped = False
    if overlap > 0 and not is_rev_group:
        lqe = left.query_alignment_end
        rqs = right.query_alignment_start

        def _qpos_of_ref(aln, ref_pos):
            """Query position mapping to ref_pos by walking the CIGAR.
            If ref_pos falls inside a D, returns the left edge."""
            ref = aln.reference_start
            q = aln.query_alignment_start
            for op, length in aln.cigartuples:
                if op in (0, 7, 8):  # M, =, X
                    if ref <= ref_pos < ref + length:
                        return q + (ref_pos - ref)
                    ref += length
                    q += length
                elif op == 1:  # I: solo query
                    q += length
                elif op in (2, 3):  # D, N: solo referencia
                    if ref <= ref_pos < ref + length:
                        return q  # left edge of the gap
                    ref += length
            return None

        def _ref_of_qpos(aln, qpos):
            """Reference position corresponding to qpos (CIGAR-aware).
            If qpos falls inside an I, returns the reference position
            just before the insertion."""
            ref = aln.reference_start
            q = aln.query_alignment_start
            for op, length in aln.cigartuples:
                if op in (0, 7, 8):  # M
                    if q <= qpos < q + length:
                        return ref + (qpos - q)
                    ref += length
                    q += length
                elif op == 1:  # I
                    if q <= qpos < q + length:
                        return ref  # position before the insertion
                    q += length
                elif op in (2, 3):  # D
                    ref += length
            return None

        # j_exp: query position of the junction under the LEFT alignment
        # (where the left alignment reaches reference position ds)
        j_exp = _qpos_of_ref(left, ds)
        if j_exp is not None and rqs <= j_exp < lqe:
            # Verify that under the RIGHT alignment, that same query
            # position corresponds to the reference
            ref_at_j = _ref_of_qpos(right, j_exp)
            if ref_at_j == de:
                d_start, d_end = ds, de
                d_len = d_end - d_start
                snapped = True

                # Detect insertions AT the junction (inside the overlap):
                # a junction insertion appears as an I in the CIGAR of
                # BOTH alignments, in the overlap region. It is counted
                # ONCE (from the left CIGAR) to avoid double counting.
                # This prevents the snap from "erasing" the insertion.
                junction_ins = 0
                ref_c = left.reference_start
                q_c = left.query_alignment_start
                for op, length in left.cigartuples:
                    if op in (0, 7, 8):  # M
                        ref_c += length
                        q_c += length
                    elif op == 1:  # I: query only
                        # insertion inside the overlap [rqs, lqe)
                        if rqs <= q_c and (q_c + length) <= lqe:
                            junction_ins += length
                        q_c += length
                    elif op in (2, 3):  # D
                        ref_c += length
                if junction_ins > 0:
                    ins_total = junction_ins

    return {
        "d_start": d_start, "d_end": d_end, "d_len": d_len,
        "ins_5p": 0, "ins_3p": ins_total,
        "ins_total": ins_total,
        "source": "split_read",
        "query_gap": query_gap,
        "snapped_to_expected": snapped,
    }


def classify_deletion(ev: ReadEvidence, p: Params) -> Tuple[Optional[str], dict]:
    """
    If the read has a deletion consistent with the expected edit, returns
    (subclass, info). Otherwise returns (None, {}).

    Subclasses: DEL_EXACT / DEL_EXTENDED / DEL_TRUNCATED / DEL_WITH_INSERTION

    The deletion is inferred from two sources (either triggers the class):
      1) A large D event inside the CIGAR of the primary alignment.
      2) Split-read: two segments of the same strand flanking the expected
         region (the typical case when minimap2 splits the read into 5' + 3').
    """
    ds = p.deletion_start - 1
    de = p.deletion_end
    expected_len = de - ds
    tol_exact = p.breakpoint_tolerance
    search_w = p.nhej_search_window
    ins_threshold = p.min_junction_insertion

    events: List[dict] = []
    wt = best_primary(ev.wt_alns)
    if wt is not None and (wt.mapping_quality or 0) >= p.min_mapq:
        events.extend(find_junction_events(wt, p.min_sv_deletion))

    split_ev = _infer_deletion_from_split(ev, p)
    if split_ev is not None and split_ev["d_len"] >= p.min_sv_deletion:
        events.append(split_ev)

    # R3EB_B patch: if there was no CIGAR-D or split-read, try to
    # reconstruct the junction from soft-clipped tails (gives OBSERVED
    # breakpoints, so it is preferred over the EDIT-alignment fallback).
    if not events:
        events.extend(_infer_deletion_from_softclip(ev, p))

    # If there are still no events, search directly for the junction in
    # the read sequence (critical for small deletions, where the EDIT-WT
    # score margin barely exceeds the noise).
    if not events:
        junction_ev = _infer_deletion_from_junction_search(ev, p)
        if junction_ev is not None:
            events.append(junction_ev)

    # If there are still no events, fall back to the alignment against EDIT
    if not events:
        edit_ev = _infer_deletion_from_edit_alignment(ev, p)
        if edit_ev is not None:
            events.append(edit_ev)

    if not events:
        return None, {}

    # Keep the event whose breakpoints are closest to the expected ones
    def dist_to_expected(e):
        return abs(e["d_start"] - ds) + abs(e["d_end"] - de)
    ev_best = min(events, key=dist_to_expected)

    rs, re_, ln = ev_best["d_start"], ev_best["d_end"], ev_best["d_len"]
    bp5_offset = rs - ds
    bp3_offset = re_ - de
    ins_total = ev_best.get("ins_total", 0)
    source = ev_best.get("source", "cigar_D")

    # In cigar_D / split_read / softclip_junction the breakpoints are
    # observed; we check the NHEJ window. For edit_alignment the
    # breakpoints are assumed = expected, so it does not apply.
    if source in ("cigar_D", "split_read", "softclip_junction"):
        if abs(bp5_offset) > search_w or abs(bp3_offset) > search_w:
            return None, {}

    info = {
        "obs_start": rs, "obs_end": re_, "obs_len": ln,
        "bp5_offset": bp5_offset, "bp3_offset": bp3_offset,
        "ins_5p": ev_best.get("ins_5p", 0),
        "ins_3p": ev_best.get("ins_3p", 0),
        "ins_total": ins_total,
        "source": source,
        # events observed around the junction (for the web chart);
        # None if the primary WT alignment does not contain the full D
        "junction_pattern": _junction_pattern(
            wt, rs, re_, p.wt_seq, theo_start=ds, theo_end=de),
    }
    if source == "edit_alignment":
        info["edit_cov"] = ev_best.get("edit_cov", 0)
        info["missing_edit"] = ev_best.get("missing_edit", 0)
        info["big_internal_d"] = ev_best.get("big_internal_d", 0)

    # ---- Decide the subclass ----
    delta_len = ln - expected_len

    # 1) NHEJ junction insertion (with approximately expected deletion size)
    if ins_total >= ins_threshold and abs(delta_len) <= tol_exact:
        info["rule"] = "DEL_with_insertion"
        return "DEL_WITH_INSERTION", info

    # 2) Deletion more extensive than expected (additional NHEJ resection)
    if delta_len > tol_exact:
        info["rule"] = "DEL_extended"
        return "DEL_EXTENDED", info

    # 3) Deletion shorter than expected (microhomology)
    if delta_len < -tol_exact:
        info["rule"] = "DEL_truncated"
        return "DEL_TRUNCATED", info

    # 4) Exact deletion
    if source == "cigar_D" and \
       (abs(bp5_offset) > tol_exact or abs(bp3_offset) > tol_exact):
        info["rule"] = "DEL_shifted"  # right size but shifted
        return "DEL_EXACT", info
    info["rule"] = "DEL_exact"
    return "DEL_EXACT", info


def is_wt(ev: ReadEvidence, p: Params) -> bool:
    wt = best_primary(ev.wt_alns)
    if wt is None or (wt.mapping_quality or 0) < p.min_mapq:
        return False
    if find_large_deletions(wt, p.min_sv_deletion):
        return False
    if aligned_query_fraction(wt) < 0.85:
        return False
    if any(a.is_supplementary for a in ev.wt_alns):
        return False
    return p.wt_min <= ev.length <= p.wt_max


def classify_truncated(ev: ReadEvidence, p: Params) -> Tuple[Optional[str], dict]:
    """
    Tells apart TRUNCATED reads (not covering the full amplicon) according
    to whether their best alignment prefers WT, EDIT or both equally.

    This is critical in long amplicons sequenced with Nanopore, where a
    very high percentage of reads truncate below the expected size. These
    reads do NOT distinguish WT from EDIT unless they span the cut site,
    so we separate them as "not informative".
    """
    wt = best_primary(ev.wt_alns)
    ed = best_primary(ev.edit_alns)
    as_wt = alignment_score(wt) if wt is not None else 0
    as_ed = alignment_score(ed) if ed is not None else 0

    # If no alignment passes the minimum MAPQ, it is not "truncated" but junk
    if (wt is None or (wt.mapping_quality or 0) < p.min_mapq) and \
       (ed is None or (ed.mapping_quality or 0) < p.min_mapq):
        return None, {}

    # Does the read span any of the breakpoints in WT?
    ds = p.deletion_start - 1
    de = p.deletion_end
    tol = p.breakpoint_tolerance
    crosses_bp = False
    if wt is not None:
        rs, re_ = wt.reference_start, wt.reference_end
        if (rs < ds - tol and re_ > ds + tol) or (rs < de - tol and re_ > de + tol):
            crosses_bp = True

    # If it spans a breakpoint it is NOT truncated in the informative sense:
    # it should already have been called WT, DEL_* or INV before reaching
    # here. If it gets here crossing a BP, it is a rare case → OTHER.
    if crosses_bp:
        return None, {}

    # Score-based decision
    info = {"AS_wt": as_wt, "AS_edit": as_ed, "length": ev.length}
    margin = 0.05  # 5 % margin to consider the difference real
    if as_ed > as_wt * (1 + margin):
        return "EDIT_TRUNCATED", {**info, "rule": "truncated_prefers_edit"}
    if as_wt > as_ed * (1 + margin):
        return "WT_TRUNCATED", {**info, "rule": "truncated_prefers_wt"}
    return "AMBIGUOUS_TRUNCATED", {**info, "rule": "truncated_identical_region"}


def classify_read(ev: ReadEvidence, p: Params) -> Tuple[str, dict]:
    # 1) Inversion takes priority (complex structure)
    ok, info = is_inversion(ev, p)
    if ok:
        return "INV", info
    # 2) Deletion (with NHEJ subclassification)
    sub, info = classify_deletion(ev, p)
    if sub is not None:
        return sub, info
    # 3) Full wild-type
    if is_wt(ev, p):
        return "WT", {"rule": "WT_colinear"}
    # 4) Partial WT: spans at least one breakpoint, prefers WT and there is
    #    no evidence of a large deletion. It is informative (unedited WT)
    #    even if it does not cover the whole amplicon.
    wt = best_primary(ev.wt_alns)
    ed = best_primary(ev.edit_alns)
    if wt is not None and (wt.mapping_quality or 0) >= p.min_mapq \
       and not find_large_deletions(wt, p.min_sv_deletion):
        ds = p.deletion_start - 1
        de = p.deletion_end
        tol = p.breakpoint_tolerance
        rs, re_ = wt.reference_start, wt.reference_end
        crosses_bp = (rs < ds - tol and re_ > ds + tol) or \
                     (rs < de - tol and re_ > de + tol)
        as_wt = alignment_score(wt)
        as_ed = alignment_score(ed) if ed is not None else 0
        if crosses_bp and as_wt >= as_ed * 1.05:
            return "WT_PARTIAL", {
                "rule": "WT_partial_crosses_bp",
                "AS_wt": as_wt, "AS_edit": as_ed,
                "length": ev.length,
            }
    # 5) Truncated: tell apart preferring WT, EDIT or ambiguous
    sub, info = classify_truncated(ev, p)
    if sub is not None:
        return sub, info
    # 6) The rest
    return "OTHER", {}


# ---------- Public API ------------------------------------------------------

def run_classification(wt_records, edit_records, params: Params,
                       out_tsv: Path, out_summary: Path,
                       out_xlsx: Optional[Path] = None,
                       microindel_reads: Optional[set] = None) -> dict:
    ev = collect_evidence_from_records(wt_records, edit_records)
    rows = []
    counts = Counter()
    junction_patterns: Dict[str, tuple] = {}
    for rid, e in ev.items():
        cls, info = classify_read(e, params)
        counts[cls] += 1
        if cls and str(cls).startswith("DEL"):
            junction_patterns[rid] = info.get("junction_pattern") or ()
        rows.append({
            "read_id": rid,
            "length": e.length,
            "class": cls,
            "n_wt_alns": len(e.wt_alns),
            "n_edit_alns": len(e.edit_alns),
            "AS_wt": alignment_score(best_primary(e.wt_alns)) if best_primary(e.wt_alns) else "",
            "AS_edit": alignment_score(best_primary(e.edit_alns)) if best_primary(e.edit_alns) else "",
            "rule": info.get("rule", ""),
            "obs_start": info.get("obs_start", ""),
            "obs_end": info.get("obs_end", ""),
            "obs_len": info.get("obs_len", ""),
            "bp5_offset": info.get("bp5_offset", ""),
            "bp3_offset": info.get("bp3_offset", ""),
            "ins_total": info.get("ins_total", ""),
            "details": ";".join(
                f"{k}={v}" for k, v in info.items()
                if k not in ("rule", "obs_start", "obs_end", "obs_len",
                             "bp5_offset", "bp3_offset", "ins_total",
                             "junction_pattern")
            ),
        })

    # ---- Recurrent deletions (for the web junction chart) -----
    # Groups DEL reads by observed breakpoints (0-based, half-open) AND
    # by junction pattern (junction insertions and additional flank
    # deletions). Nanopore noise scatters breakpoints by ±a few nt:
    # deletions whose two ends fall within <= _TOPDEL_TOL nt of an already
    # counted event (weighted mean) with the SAME junction pattern are
    # merged into that event.
    _TOPDEL_TOL = 10
    del_events: list = []          # [{start, end, n, ins_total, pattern}]
    for r in rows:
        if not str(r["class"]).startswith("DEL"):
            continue
        try:
            s_, e_ = int(r["obs_start"]), int(r["obs_end"])
        except (TypeError, ValueError):
            continue
        if e_ <= s_:
            continue
        try:
            ins_ = max(0, int(r["ins_total"] or 0))
        except (TypeError, ValueError):
            ins_ = 0
        pat_ = junction_patterns.get(r["read_id"])
        # grouping key: junction insertion + flank events with positions
        # rounded to 5 nt (Nanopore noise shifts them by ±a few nt);
        # cluster coordinates are not part of the key
        if pat_:
            key_ = (pat_[2], tuple(
                (op, 5 * round(rel / 5), ln)
                for op, rel, ln, _ins in pat_[3]))
        else:
            key_ = ()
        for ev in del_events:
            if (ev["pattern_key"] == key_
                    and abs(ev["start"] - s_) <= _TOPDEL_TOL
                    and abs(ev["end"] - e_) <= _TOPDEL_TOL):
                w = ev["n"]
                ev["start"] = round((ev["start"] * w + s_) / (w + 1))
                ev["end"] = round((ev["end"] * w + e_) / (w + 1))
                ev["n"] += 1
                ev["ins_total"] += ins_
                break
        else:
            del_events.append(
                {"start": s_, "end": e_, "n": 1, "ins_total": ins_,
                 "pattern_key": key_, "pattern": pat_})
    del_events.sort(key=lambda ev: -ev["n"])
    top_deletions = [
        {**ev, "length": ev["end"] - ev["start"]}
        for ev in del_events[:12]
    ]

    df = pd.DataFrame(rows)

    # ---- Optional statistical layer: noise calibration with the sample's
    # WT reads (does not alter classes; adds empirical p-values).
    calib_params = getattr(params, "calibration", True)
    calib_summary = None
    if calib_params:
        from .calibration import annotate_with_significance
        classes_by_read = {r["read_id"]: r["class"] for r in rows}
        try:
            calib_summary = annotate_with_significance(rows, ev, classes_by_read)
        except Exception as e:            # the layer never breaks the pipeline
            calib_summary = None
            print(f"  [WARNING] statistical calibration disabled: {e}")
        if calib_summary is None:
            print("  [WARNING] statistical calibration skipped: "
                  f"fewer than 20 WT reads in the sample")
        df = pd.DataFrame(rows)

    df.to_csv(out_tsv, sep="\t", index=False)

    total = sum(counts.values()) or 1
    non_info = sum(counts.get(k, 0) for k in NON_INFORMATIVE_CLASSES)
    informative = total - non_info or 1

    rows_summary = [
        {"class": k, "description": CLASS_DESC[k],
         "reads": counts.get(k, 0),
         "frequency_pct": round(100 * counts.get(k, 0) / total, 3),
         "frequency_pct_informative": round(100 * counts.get(k, 0) / informative, 3)
                                       if k not in NON_INFORMATIVE_CLASSES else ""}
        for k in CLASS_ORDER
    ]
    # Aggregates
    del_any = sum(counts.get(k, 0) for k in DEL_CLASSES)
    edited_any = sum(counts.get(k, 0) for k in EDITED_CLASSES)
    wt_any = sum(counts.get(k, 0) for k in WT_CLASSES)
    rows_summary.append({
        "class": "WT_ANY",
        "description": "Full WT + partial WT (unedited)",
        "reads": wt_any,
        "frequency_pct": round(100 * wt_any / total, 3),
        "frequency_pct_informative": round(100 * wt_any / informative, 3),
    })
    rows_summary.append({
        "class": "DEL_ANY",
        "description": "Any deletion (exact + imprecise)",
        "reads": del_any,
        "frequency_pct": round(100 * del_any / total, 3),
        "frequency_pct_informative": round(100 * del_any / informative, 3),
    })
    rows_summary.append({
        "class": "EDITED_ANY",
        "description": "Any large edit (deletion + inversion)",
        "reads": edited_any,
        "frequency_pct": round(100 * edited_any / total, 3),
        "frequency_pct_informative": round(100 * edited_any / informative, 3),
    })
    # Microindels (optional, from the per-guide microindel analysis): reads
    # with a microindel at a guide cut that are not already a large deletion
    # or inversion complete the editing total. They are reported as their
    # own row and inside EDITED_TOTAL so that the two aggregates add up.
    if microindel_reads:
        class_by_read = {r["read_id"]: r["class"] for r in rows}
        micro_extra = 0          # microindel reads not already DEL_*/INV
        micro_extra_info = 0     # of those, the informative ones
        for rid in microindel_reads:
            c = class_by_read.get(rid)
            if c is None or c in EDITED_CLASSES:
                continue
            micro_extra += 1
            if c not in NON_INFORMATIVE_CLASSES:
                micro_extra_info += 1
        if micro_extra:
            rows_summary.append({
                "class": "MICROINDEL",
                "description": "Reads with microindels at a guide cut "
                               "(no large deletion or inversion)",
                "reads": micro_extra,
                "frequency_pct": round(100 * micro_extra / total, 3),
                "frequency_pct_informative":
                    round(100 * micro_extra_info / informative, 3),
            })
            rows_summary.append({
                "class": "EDITED_TOTAL",
                "description": "Any edit (deletion + inversion + microindel)",
                "reads": edited_any + micro_extra,
                "frequency_pct": round(100 * (edited_any + micro_extra) / total, 3),
                "frequency_pct_informative":
                    round(100 * (edited_any + micro_extra_info) / informative, 3),
            })
    rows_summary.append({
        "class": "INFORMATIVE",
        "description": "Reads spanning the cut site (useful denominator)",
        "reads": informative,
        "frequency_pct": round(100 * informative / total, 3),
        "frequency_pct_informative": 100.0,
    })
    rows_summary.append({
        "class": "TOTAL", "description": "Total reads",
        "reads": total, "frequency_pct": 100.0, "frequency_pct_informative": "",
    })
    if calib_summary is not None:
        rows_summary.append({
            "class": "CALIB_NULL",
            "description": "WT reads used to calibrate noise (empirical null)",
            "reads": calib_summary["n_null"],
            "frequency_pct": round(100 * calib_summary["n_null"] / total, 3),
            "frequency_pct_informative": "",
        })
        rows_summary.append({
            "class": "CALIB_SIG",
            "description": f"Edited reads with p < {calib_summary['p_threshold']} "
                           "(significantly above WT noise)",
            "reads": calib_summary["n_edited_sig"],
            "frequency_pct": round(100 * calib_summary["n_edited_sig"] / total, 3),
            "frequency_pct_informative": "",
        })
        rows_summary.append({
            "class": "CALIB_EXP_FP",
            "description": "Expected false positives under H0 (sum of the "
                           "p-values of edited reads)",
            "reads": calib_summary["expected_fp"],
            "frequency_pct": "",
            "frequency_pct_informative": "",
        })
    summary = pd.DataFrame(rows_summary)
    summary.to_csv(out_summary, sep="\t", index=False)

    if out_xlsx is not None:
        with pd.ExcelWriter(out_xlsx, engine="openpyxl") as xw:
            summary.to_excel(xw, sheet_name="Summary", index=False)
            df.to_excel(xw, sheet_name="Per_read", index=False)

    return {
        "total_reads": total,
        "counts": dict(counts),
        "summary": summary.to_dict(orient="records"),
        "top_deletions": top_deletions,
    }
