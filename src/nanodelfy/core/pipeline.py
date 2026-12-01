"""Orchestrator: reads inputs, runs filtering + alignment + classification."""
from __future__ import annotations
import shutil, zipfile, traceback
from pathlib import Path
from typing import Callable

from .refs import build_edited_reference, parse_first_fasta_record
from .filter_align import filter_reads, align_minimap2
from .classify import Params, run_classification
from .microindel import (run_microindel_analysis, parse_guides,
                        locate_cut_sites, _allele_segments)
from .frt import analyze_frt


# Minimum number of reads for a recurrent deletion junction to be shown
# in the web chart "Recurrent deletions: junction sequence".
_MIN_JUNCTION_DISPLAY_READS = 6


def run_full_pipeline(
    job_dir: Path,
    fastq_path: Path,
    wt_fasta_path: Path,
    sample_name: str,
    params: dict,
    log: Callable[[str], None] = print,
    set_progress: Callable[[int, str], None] = lambda p, s: None,
) -> dict:
    """
    Runs the pipeline in job_dir and returns a dict of output paths and stats.
    """
    job_dir = Path(job_dir)
    out_dir = job_dir / "results"
    out_dir.mkdir(parents=True, exist_ok=True)

    # ------- 0) Deletion coordinates: explicit or derived from guides
    wt_fa = job_dir / "amplicon_WT.fa"
    edit_fa = job_dir / "amplicon_EDIT.fa"
    shutil.copy(wt_fasta_path, wt_fa)
    wt_seq = str(parse_first_fasta_record(wt_fa).seq).upper()

    if not params.get("deletion_start") or not params.get("deletion_end"):
        guides_text = params.get("guides", "") or ""
        guides = parse_guides(guides_text) if guides_text.strip() else {}
        if len(guides) < 2:
            raise ValueError(
                "Deletion coordinates missing (deletion_start/"
                "deletion_end). Provide them, or enter at least two guides "
                "to derive them from their cut sites.")
        log("Deletion coordinates not provided: deriving them from guide "
            "cut sites...")
        cut_sites = locate_cut_sites(
            wt_seq, guides,
            nuclease=params.get("nuclease", "cas9"),
            max_mismatch=params.get("guide_max_mismatch", 1), log=log)
        pairs = [(a, b) for a in cut_sites for b in cut_sites
                 if a.guide_label != b.guide_label and a.cut_pos < b.cut_pos]
        if not pairs:
            raise ValueError(
                "No cut sites from two distinct guides were located in "
                "the WT amplicon; the theoretical deletion cannot be derived.")
        lo, hi = max(pairs, key=lambda p: p[1].cut_pos - p[0].cut_pos)
        # cut_pos is 0-based "between bases": the deletion spans
        # [lo.cut_pos, hi.cut_pos) → 1-based inclusive lo.cut_pos+1..hi.cut_pos
        params = {**params,
                  "deletion_start": lo.cut_pos + 1,
                  "deletion_end": hi.cut_pos}
        log(f"  Deletion derived from the guides ({lo.nuclease}): "
            f"{hi.cut_pos - lo.cut_pos} nt, coordinates "
            f"{params['deletion_start']}-{params['deletion_end']} (1-based)")

    # ------- 1) Build the edited reference
    set_progress(10, "Building edited reference")
    log("[1/4] Building edited reference...")
    ref_stats = build_edited_reference(
        wt_fa, edit_fa,
        deletion_start=params["deletion_start"],
        deletion_end=params["deletion_end"],
    )
    log(f"  WT: {ref_stats['wt_length']} nt · EDIT: {ref_stats['edit_length']} nt "
        f"· deletion: {ref_stats['deletion_size']} nt")

    # ------- 2) Filtering
    set_progress(25, "Filtering reads")
    log("[2/4] Filtering by quality and length...")
    filt_fq = out_dir / f"{sample_name}.filt.fastq.gz"
    filt_stats = filter_reads(
        fastq_path, filt_fq,
        min_quality=params.get("min_quality", 10),
        min_length=params.get("min_length", 200),
        max_length=params.get("max_length", 5000),
        log=log,
    )

    # ------- 3) Dual alignment
    set_progress(45, "Aligning against REF_WT")
    log("[3/4] Aligning against both references...")
    bam_wt = out_dir / f"{sample_name}.WT.bam"
    bam_edit = out_dir / f"{sample_name}.EDIT.bam"
    wt_records = align_minimap2(filt_fq, wt_fa, bam_wt, log=log)
    set_progress(65, "Aligning against REF_EDIT")
    edit_records = align_minimap2(filt_fq, edit_fa, bam_edit, log=log)

    # ------- 4) Microindels around guide cut sites (optional)
    # Runs BEFORE the classification so that the reads with a microindel
    # can be folded into the classification summary (MICROINDEL and
    # EDITED_TOTAL rows).
    set_progress(85, "Analyzing microindels at guide cut sites")
    micro_stats = None
    theoretical = None
    guides_text = params.get("guides", "")
    if guides_text and guides_text.strip():
        log("[4/5] Microindels around guide cut sites...")
        guides = parse_guides(guides_text)
        if guides:
            # Theoretical deletion between the cut sites of two distinct
            # guides, using the cutting rule of the chosen nuclease (cas9:
            # blunt cut; cas12a: center of the staggered cut region)
            try:
                cut_sites = locate_cut_sites(
                    wt_seq, guides,
                    nuclease=params.get("nuclease", "cas9"),
                    max_mismatch=params.get("guide_max_mismatch", 1),
                    log=log)
                pairs = [(a, b) for a in cut_sites for b in cut_sites
                         if a.guide_label != b.guide_label
                         and a.cut_pos < b.cut_pos]
                if pairs:
                    lo, hi = max(pairs,
                                key=lambda p: p[1].cut_pos - p[0].cut_pos)
                    theoretical = {
                        "start": lo.cut_pos, "end": hi.cut_pos,
                        "size": hi.cut_pos - lo.cut_pos,
                        "guide5": lo.guide_label, "guide3": hi.guide_label,
                        "nuclease": lo.nuclease,
                        "cut5": lo.cut_1based, "cut3": hi.cut_1based,
                    }
                    log(f"  Theoretical deletion ({lo.nuclease}): "
                        f"{hi.cut_pos - lo.cut_pos} nt between {lo.site_id} "
                        f"and {hi.site_id}")
            except ValueError as e:
                log(f"  [WARNING] theoretical deletion not computed: {e}")
            micro_stats = run_microindel_analysis(
                filt_fq, wt_fa, guides,
                out_prefix=out_dir / sample_name,
                window=params.get("microindel_window", 20),
                max_indel=params.get("microindel_max_indel", 50),
                large_del_threshold=params.get("microindel_large_del_threshold", 100),
                min_mapq=params.get("min_mapq", 20),
                nuclease=params.get("nuclease", "cas9"),
                guide_max_mismatch=params.get("guide_max_mismatch", 1),
                snp_min_alt_freq=params.get("snp_min_alt_freq", 0.20),
                snp_min_depth=params.get("snp_min_depth", 10),
                log=log,
            )
        else:
            log("  [WARNING] No guide could be parsed; step skipped")

    # ------- 5) Classification (needs the microindel reads for the
    # ------- MICROINDEL / EDITED_TOTAL rows of the summary)
    set_progress(90, "Classifying reads")
    log("[5/5] Classifying reads...")
    # (wt_seq was read in step 0; R3EB_B patch: reconstruct junctions
    # from soft-clips using the WT sequence)
    p = Params(
        deletion_start=params["deletion_start"],
        deletion_end=params["deletion_end"],
        wt_length=ref_stats["wt_length"],
        wt_seq=wt_seq,
        breakpoint_tolerance=params.get("breakpoint_tolerance", 50),
        min_sv_deletion=params.get("min_sv_deletion", 1500),
        min_edit_ref_coverage=params.get("min_edit_ref_coverage", 0.80),
        min_mapq=params.get("min_mapq", 20),
        wt_min=params.get("wt_min"),
        wt_max=params.get("wt_max"),
        nhej_search_window=params.get("nhej_search_window", 500),
        min_junction_insertion=params.get("min_junction_insertion", 5),
        calibration=params.get("calibration", True),
    )
    cls_stats = run_classification(
        wt_records, edit_records, p,
        out_tsv=out_dir / f"{sample_name}.read_classification.tsv",
        out_summary=out_dir / f"{sample_name}.summary.tsv",
        out_xlsx=out_dir / f"{sample_name}.results.xlsx",
        microindel_reads=(micro_stats or {}).get("microindel_read_ids"),
    )
    # internal field (large): do not serialize it into the job JSON
    if micro_stats is not None:
        micro_stats.pop("microindel_read_ids", None)

    # Optional FRT module (heritage of the MmC7/FRT analysis): conservative
    # analysis of the FRT region, separate from the historical structural
    # classifier. Activation:
    #   - params["frt_analysis"] is True/False: explicit.
    #   - if undefined ("auto"): activated when any guide is the canonical FRT
    #     (historical behaviour, for existing FRT presets).
    # The module guide can be changed with params["frt_guide"].
    frt_stats = None
    _frt_mode = params.get("frt_analysis", None)
    _frt_guide = params.get("frt_guide", "TCCTATTCTCTAGAAAGTAT")
    _activate_frt = bool(_frt_mode) if _frt_mode is not None else (
        guides_text and any(g.replace("U", "T").upper() == _frt_guide
                            for g in parse_guides(guides_text).values()))
    if _activate_frt:
        try:
            frt_stats = analyze_frt(
                filt_fq, wt_fa, edit_fa, out_dir / sample_name,
                guide=_frt_guide,
                ds=params["deletion_start"] - 1, de=params["deletion_end"],
                min_mapq=params["min_mapq"])
        except AssertionError as e:
            log(f"  [WARNING] references not compatible with the FRT-specific module: {e}")

    # ------- ZIP for IGV
    set_progress(95, "Packaging BAMs for IGV")
    log("Packaging BAMs for IGV...")
    igv_zip = out_dir / f"{sample_name}.BAMs_for_IGV.zip"
    with zipfile.ZipFile(igv_zip, "w", zipfile.ZIP_STORED) as zf:
        for f in [wt_fa, wt_fa.with_suffix(".fa.fai"),
                  edit_fa, edit_fa.with_suffix(".fa.fai"),
                  bam_wt, Path(str(bam_wt) + ".bai"),
                  bam_edit, Path(str(bam_edit) + ".bai")]:
            if f.exists():
                zf.write(f, arcname=f.name)

    set_progress(100, "Done")
    log("Pipeline completed.")
    files = {
        "summary_tsv":  str(out_dir / f"{sample_name}.summary.tsv"),
        "perread_tsv":  str(out_dir / f"{sample_name}.read_classification.tsv"),
        "excel":        str(out_dir / f"{sample_name}.results.xlsx"),
        "igv_zip":      str(igv_zip),
        "bam_wt":       str(bam_wt),
        "bam_edit":     str(bam_edit),
        "ref_wt":       str(wt_fa),
        "ref_edit":     str(edit_fa),
    }
    if micro_stats:
        files.update({
            "micro_per_read": micro_stats["files"]["per_read"],
            "micro_summary":  micro_stats["files"]["summary"],
            "micro_alleles":  micro_stats["files"]["alleles"],
            **({"micro_haplotypes": micro_stats["files"]["haplotypes"]}
               if micro_stats["files"].get("haplotypes") else {}),
            **({"micro_backgrounds": micro_stats["files"]["backgrounds"]}
               if micro_stats["files"].get("backgrounds") else {}),
        })
    if frt_stats:
        files.update({
            "frt_structure": str(out_dir / f"{sample_name}.frt_structure_summary.tsv"),
            "frt_structure_per_read": str(out_dir / f"{sample_name}.frt_structure_reads.tsv"),
            "frt_no_deletion": str(out_dir / f"{sample_name}.frt_no_deletion_summary.tsv"),
            "frt_no_deletion_per_read": str(out_dir / f"{sample_name}.frt_no_deletion_reads.tsv"),
        })
    # --- Map of recurrent deletions (for the web read chart):
    # half-open 0-based coordinates, guide cuts and expected deletion.
    deletion_view = None
    if cls_stats and cls_stats.get("top_deletions"):
        cuts = []
        if micro_stats:
            for r in micro_stats.get("summary", []):
                cp = r.get("cut_pos_0based")
                if isinstance(cp, int):
                    cuts.append({"site": r["site"], "pos": cp})

        def _nearest_guide(pos: int):
            best, d = None, 60          # ±60 nt around the cut
            for c in cuts:
                dd = abs(c["pos"] - pos)
                if dd <= d:
                    best, d = c["site"], dd
            return best

        total_reads = cls_stats.get("total_reads") or 1
        _FLANK = 30                 # nt of context on each side of the junction

        def _flanks(d: dict) -> dict:
            """Observed sequence segments around the junction.

            Uses the observed junction pattern (D cluster in the CIGAR):
            interval [c_start, c_end) for the bar, junction insertion
            (read bases inside the cluster, blue) and D/I events in the
            flanks (crossed out in red / blue). Without a pattern
            (deletion inferred without a full D in the alignment) it is
            reconstructed from the reference.
            """
            pat = d.get("pattern")
            if pat and len(pat) == 4:
                c_start, c_end, ins_union, flanks = pat
                c_start, c_end = int(c_start), int(c_end)
                s0 = max(0, c_start - _FLANK)
                e1 = min(len(wt_seq), c_end + _FLANK)
                evs_f5, evs_f3 = [], []
                for op, rel, _ln, ins in flanks:
                    rpos = c_start + rel
                    ev = (op, rpos, _ln, ins or "")
                    if rpos < c_start:
                        evs_f5.append(ev)
                    elif rpos >= c_end:
                        evs_f3.append(ev)
                f5 = _allele_segments(wt_seq, s0, c_start, evs_f5) or \
                    [{"t": "m", "seq": wt_seq[s0:c_start]}]
                f3 = _allele_segments(wt_seq, c_end, e1, evs_f3) or \
                    [{"t": "m", "seq": wt_seq[c_end:e1]}]
                # the cluster interval (bar + flanks) takes precedence over
                # the average of breakpoints when displaying the junction
                return {"start": c_start, "end": c_end,
                        "length": c_end - c_start,
                        "flank5": f5, "flank3": f3,
                        "junction_insertion": ins_union or ""}
            start, end = d["start"], d["end"]
            s0 = max(0, start - _FLANK)
            e1 = min(len(wt_seq), end + _FLANK)
            return {"flank5": [{"t": "m", "seq": wt_seq[s0:start]}],
                    "flank3": [{"t": "m", "seq": wt_seq[end:e1]}],
                    "junction_insertion": ""}

        deletions = []
        for d in cls_stats["top_deletions"]:
            # without an observed junction (deletion not complete in the
            # alignment, e.g. partial reads) the variant cannot be drawn:
            # left out of the chart (still counted in the classification)
            if not d.get("pattern"):
                continue
            # only recurrent junctions are shown in the chart: those seen
            # in at least 6 reads (below that, they are likely noise)
            if d.get("n", 0) < _MIN_JUNCTION_DISPLAY_READS:
                continue
            item = {**d, **_flanks(d)}      # may adjust start/end/length
            g5, g3 = _nearest_guide(item["start"]), _nearest_guide(item["end"])
            item["pct"] = round(100.0 * d["n"] / total_reads, 2)
            item["from_guide"] = g5 or ""
            item["to_guide"] = g3 or ""
            item["label"] = " → ".join(x for x in (g5, g3) if x) or \
                f"del {item['start'] + 1}-{item['end']}"
            deletions.append(item)
            for k in ("pattern", "pattern_key"):   # internal: not in the JSON
                deletions[-1].pop(k, None)
        deletion_view = {
            "ref_len": ref_stats["wt_length"] if ref_stats else None,
            "expected": {"start": params["deletion_start"] - 1,
                        "end": params["deletion_end"]},
            "theoretical": theoretical,
            "cuts": cuts,
            "deletions": deletions,
        }

    return {
        "ref_stats": ref_stats,
        "filt_stats": filt_stats,
        "classification": cls_stats,
        "microindels": micro_stats,
        "frt": frt_stats,
        "deletion_view": deletion_view,
        "files": files,
    }
