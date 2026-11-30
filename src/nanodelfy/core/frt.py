"""Theoretical deletion and local changes in FRT, with conservative exclusions.

"Perfect" means a junction sequence compatible with the theoretical
reference, not unique identification of the biological cut point within
the repeat. Does not infer ends from overlapping segments. Windows-compatible.
"""
from __future__ import annotations
import csv
import json
from collections import Counter
from pathlib import Path
import mappy as mp
from .microindel import (
    _extract_events, _oriented_fragment, normalize_events, locate_cut_sites,
)

CLASSES = (
    "DELETION_THEORETICAL_EXACT_JUNCTION",
    "DELETION_LARGE_DIFFERENT_JUNCTION",
    "DELETION_LARGE_UNRESOLVED_JUNCTION",
    "NO_LARGE_DELETION", "NOT_EVALUABLE",
)


def write_tsv(path, rows, fields=None):
    fields = fields or list(rows[0])
    with open(path, "w", encoding="utf-8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=fields, delimiter="\t")
        w.writeheader()
        w.writerows(rows)


def read_fasta(path):
    return "".join(x.strip() for x in Path(path).read_text().splitlines()
                   if not x.startswith(">")).upper()


def _query_borders(hit, position):
    """Exact boundaries inside M, never inside D or I."""
    r, q = hit.r_st, 0
    result = []
    for length, op in hit.cigar:
        if op in (0, 7, 8):
            if r <= position <= r + length:
                result.append(q + position - r)
            r += length
            q += length
        elif op == 1:
            q += length
        elif op in (2, 3):
            r += length
    return sorted(set(result))


def observation(hit, seq, qual, ref, lo, hi):
    """Localized evidence [lo,hi), reference-oriented."""
    frag, quality = _oriented_fragment(hit, seq, qual)
    events, _ = _extract_events(hit, frag, quality)
    inside = [e for e in events if
              (e.op == "D" and e.ref_start < hi and e.ref_start + e.length > lo)
              or (e.op == "I" and lo <= e.ref_start < hi)]
    normalized = normalize_events(inside, ref)
    pattern = [(e.op, e.ref_start, e.length, e.ins_seq) for e in normalized]
    substitutions = []
    r, q = hit.r_st, 0
    for length, op in hit.cigar:
        if op in (0, 7, 8):
            for p in range(max(lo, r), min(hi, r + length)):
                base = frag[q + p - r].upper()
                if base != ref[p]:
                    substitutions.append(("X", p, ref[p], base))
            r += length
            q += length
        elif op == 1:
            q += length
        elif op in (2, 3):
            r += length
    pattern.extend(substitutions)
    a, b = _query_borders(hit, lo), _query_borders(hit, hi)
    context = frag[min(a):max(b)] if a and b else ""
    return {"pattern": tuple(sorted(pattern)), "events": inside,
            "substitutions": substitutions, "context": context}


def local_call(hits, seq, qual, ref, lo, hi, min_mapq=20):
    """Compares complete alleles, including the inserted sequence."""
    eligible = [h for h in hits if h.mapq >= min_mapq
                and h.r_st <= lo - 10 and h.r_en >= hi + 10]
    obs = [observation(h, seq, qual, ref, lo, hi) for h in eligible]
    if not obs:
        return None, "no local coverage with both flanks", []
    evidence = [list(o["pattern"]) for o in obs]
    if len({o["pattern"] for o in obs}) > 1:
        return None, "discordant alleles across alignments", evidence
    i = max(range(len(eligible)), key=lambda i: eligible[i].mlen)
    return obs[i], "", evidence


def _fraction(hit, seq):
    return (hit.q_en - hit.q_st) / max(len(seq), 1)


def classify_structure(seq, qual, wt, edit, hits_wt, hits_edit,
                       ds, de, min_mapq=20, large_threshold=100):
    """Classifies by evidence from both flanks, not by read length."""
    good_wt = [h for h in hits_wt if h.mapq >= min_mapq]
    good_ed = [h for h in hits_edit if h.mapq >= min_mapq]
    spanning = [h for h in good_wt if h.r_st <= ds - 60 and h.r_en >= de + 60]
    large_events, no_large = [], []
    for h in spanning:
        frag, fq = _oriented_fragment(h, seq, qual)
        events, _ = _extract_events(h, frag, fq)
        large = [e for e in events if e.op == "D" and e.length >= large_threshold
                 and e.ref_start < de + 60 and e.ref_start + e.length > ds - 60]
        if large:
            large_events.append((h, large))
        else:
            no_large.append(h)
    junc = [h for h in good_ed if h.r_st <= ds - 80 and h.r_en >= ds + 80]
    best_wt = max((h.mlen for h in good_wt), default=0)
    best_ed = max((h.mlen for h in junc), default=0)
    edit_evidence = bool(junc) and best_ed > best_wt * 1.05
    if no_large and edit_evidence:
        return "NOT_EVALUABLE", "evidence of incompatible structures", {}
    if large_events and no_large:
        return "NOT_EVALUABLE", "retention and deletion in different segments", {}
    if large_events or edit_evidence:
        candidates = [h for h in junc if _fraction(h, seq) >= .80]
        if not candidates:
            if large_events and any(_fraction(h, seq) >= .80
                                    for h, _ in large_events):
                return "DELETION_LARGE_DIFFERENT_JUNCTION", "D >=100 nt with flanks in WT", {
                    "large_events": [str(e) for _, es in large_events for e in es]}
            return "NOT_EVALUABLE", "insufficient coverage or complex structure", {}
        o, reason, evidence = local_call(
            candidates, seq, qual, edit, ds - 30, ds + 30, min_mapq)
        if o is None:
            if "discordant" in reason:
                return "NOT_EVALUABLE", reason, {"junction_patterns": evidence}
            return "DELETION_LARGE_UNRESOLVED_JUNCTION", reason, {}
        info = {
            "observed_junction_context": o["context"],
            "theoretical_junction_context": edit[ds - 30:ds + 30],
            "junction_pattern": list(o["pattern"]),
            "note": "compatible; ends not uniquely identifiable in FRT",
        }
        if not o["pattern"] and o["context"] == edit[ds - 30:ds + 30]:
            return "DELETION_THEORETICAL_EXACT_JUNCTION", "exact junction in 60 nt", info
        if not o["context"] and not o["pattern"]:
            return "DELETION_LARGE_UNRESOLVED_JUNCTION", "local edge inside a gap", info
        # A D crossing the window edge prevents extracting 60 nt,
        # but shows the junction is not identical to the theoretical one.
        # We do not invent junction coordinates or call it perfect.
        return "DELETION_LARGE_DIFFERENT_JUNCTION", "differences in 60 nt junction", info
    if no_large:
        if not any(_fraction(h, seq) >= .80 for h in no_large):
            return "NOT_EVALUABLE", "possible concatemer or complex read", {}
        return "NO_LARGE_DELETION", "retention with both FRTs flanked", {}
    return "NOT_EVALUABLE", "cannot distinguish retention of the interval and deletion", {}


def _local_category(o):
    if o is None:
        return "NOT_EVALUABLE"
    ev, sub = o["events"], o["substitutions"]
    if any(e.op == "D" and e.length >= 100 for e in ev):
        return "LOCAL_LARGE_DELETION"
    if any(e.length > 50 for e in ev):
        return "INTERMEDIATE_INDEL"
    if ev and sub:
        return "INDEL_AND_SUBSTITUTIONS"
    if ev:
        return "SMALL_INDEL"
    if sub:
        return "SUBSTITUTIONS_ONLY"
    return "NO_CHANGES"


def analyze_frt(fastq, wt_fa, edit_fa, prefix, guide="TCCTATTCTCTAGAAAGTAT",
                min_mapq=20, ds=None, de=None):
    wt, edit = read_fasta(wt_fa), read_fasta(edit_fa)
    sites = locate_cut_sites(wt, {"FRT": guide}, log=lambda _: None)
    assert len(sites) == 2 and all(s.pam_found for s in sites)
    ds = sites[0].cut_pos if ds is None else ds
    de = sites[1].cut_pos if de is None else de
    assert wt[:ds] + wt[de:] == edit, "Theoretical reference incompatible with those cut sites"
    intervals = [(s.protospacer_start - 4, s.protospacer_start + 30) for s in sites]
    assert wt[slice(*intervals[0])] == wt[slice(*intervals[1])]
    aw = mp.Aligner(str(wt_fa), preset="map-ont", best_n=5, bw=2000, bw_long=2000)
    ae = mp.Aligner(str(edit_fa), preset="map-ont", best_n=5, bw=2000, bw_long=2000)
    rows, locals_ = [], []
    for rid, seq, qual in mp.fastx_read(str(fastq)):
        hw, he = list(aw.map(seq)), list(ae.map(seq))
        cls, reason, info = classify_structure(
            seq, qual, wt, edit, hw, he, ds, de, min_mapq)
        row = {"read_id": rid, "length": len(seq), "category": cls,
               "reason": reason, "evidence": json.dumps(info, ensure_ascii=False),
               "FRT1": "NOT_EVALUABLE", "FRT2": "NOT_EVALUABLE"}
        for i, (lo, hi) in enumerate(intervals, 1):
            if cls == "NO_LARGE_DELETION":
                o, why, evid = local_call(hw, seq, qual, wt, lo, hi, min_mapq)
                cat = _local_category(o)
            else:
                o, why, evid = None, "outside the no-large-deletion group", []
                cat = "NOT_EVALUABLE"
            row[f"FRT{i}"] = cat
            row[f"microindel_FRT{i}"] = bool(o and any(e.length <= 50 for e in o["events"]))
            row[f"substitutions_FRT{i}"] = bool(o and o["substitutions"])
            locals_.append({
                "read_id": rid, "site": f"FRT{i}", "start_1based": lo + 1,
                "end_1based": hi, "structural_category": cls,
                "local_category": cat, "reason": why,
                "observed_context": o["context"] if o else "",
                "reference_context": wt[lo:hi],
                "events": "; ".join(str(e) for e in o["events"]) if o else "",
                "has_microindel_1_50nt": row[f"microindel_FRT{i}"],
                "has_substitutions": row[f"substitutions_FRT{i}"],
                "substitutions": json.dumps(o["substitutions"] if o else []),
                "alignment_patterns": json.dumps(evid),
            })
        rows.append(row)
    counts = Counter(f["category"] for f in rows)
    total = len(rows)
    informative = total - counts["NOT_EVALUABLE"]
    large = sum(counts[c] for c in CLASSES if c.startswith("DELETION_"))
    summary = []
    for cat in CLASSES + ("TOTAL_LARGE_DELETIONS", "INFORMATIVE", "FILTERED"):
        n = (large if cat == "TOTAL_LARGE_DELETIONS" else
             informative if cat == "INFORMATIVE" else
             total if cat == "FILTERED" else counts[cat])
        summary.append({
            "category": cat, "reads": n, "filtered_denominator": total,
            "pct_of_filtered": round(100*n/total, 3) if total else "",
            "informative_denominator": informative,
            "pct_of_informative": (round(100*n/informative, 3)
                                   if informative and cat not in ("NOT_EVALUABLE", "FILTERED") else ""),
        })
    local_summary = []
    for site in ("FRT1", "FRT2", "BOTH_FRTS"):
        group = [f for f in rows if f["category"] == "NO_LARGE_DELETION"]
        if site == "BOTH_FRTS":
            ev = [f for f in group if all(f[s] != "NOT_EVALUABLE" for s in ("FRT1", "FRT2"))]
            changes = [f for f in ev if any(f[s] != "NO_CHANGES" for s in ("FRT1", "FRT2"))]
            indels = [f for f in ev if any(f[f"microindel_{s}"] for s in ("FRT1", "FRT2"))]
            sub = [f for f in ev if any(f[f"substitutions_{s}"] for s in ("FRT1", "FRT2"))]
        else:
            ev = [f for f in group if f[site] != "NOT_EVALUABLE"]
            changes = [f for f in ev if f[site] != "NO_CHANGES"]
            indels = [f for f in ev if f[f"microindel_{site}"]]
            sub = [f for f in ev if f[f"substitutions_{site}"]]
        den = len(ev)
        local_summary.append({
            "site": site, "no_large_deletion": len(group),
            "evaluable": den, "with_changes": len(changes),
            "with_indels_1_50nt": len(indels), "with_substitutions": len(sub),
            "pct_changes": round(100*len(changes)/den, 3) if den else "",
            "pct_indels": round(100*len(indels)/den, 3) if den else "",
            "pct_substitutions": round(100*len(sub)/den, 3) if den else "",
        })
    prefix = str(prefix)
    write_tsv(prefix + ".frt_structure_reads.tsv", rows)
    write_tsv(prefix + ".frt_structure_summary.tsv", summary)
    write_tsv(prefix + ".frt_no_deletion_reads.tsv", locals_)
    write_tsv(prefix + ".frt_no_deletion_summary.tsv", local_summary)
    return {"structure": summary, "local": local_summary, "n": total}
