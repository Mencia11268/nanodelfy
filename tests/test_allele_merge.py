"""Canonicalization of messy NHEJ junctions in the microindel alleles.

Reproduces the case reported by the user: an allele whose window shows an
insertion, then SHORT matched blocks interleaved with more insertions, and
finally a small deletion (crossed-out bases). The aligner scatters the
inserted sequence wherever it finds local matches, so the same repair can
be split differently across reads. The canonical form merges everything
from the first insertion up to the crossed-out bases into ONE insertion
(the interleaved matched bases are absorbed into it), keeping the
deletion as a separate crossed-out event.

Reference window (0-based) and events of the reported structure:

    ref[0:31]   GCAGAAGTGGCTCAGTGGGTTGTGCCCCGTG   matched (black)
    I@31       TGAGG                             inserted (blue)
    ref[31]    G                                 matched (black)
    I@32       A                                 inserted (blue)
    ref[32:39] GTGGGGT                           matched (black)
    I@39       TG                                inserted (blue)
    ref[39:45] GTAGCT                            matched (black)
    I@45       GGG                               inserted (blue)
    ref[45:47] AC                                matched (black)
    ref[47:49] AG                                DELETED (crossed out)
    ref[49:57] CCACCAGC                          matched (black)

Expected rendering after the merge: one 27-nt blue insertion
(TGAGGGAGTGGGGTTGGTAGCTGGGAC) followed by the crossed-out AG.
"""
import random

import pytest

from nanodelfy.core.microindel import (
    IndelEvent,
    _allele_segments,
    merge_scattered_insertions,
    normalize_events,
    run_microindel_analysis,
)

FLANK5 = "GCAGAAGTGGCTCAGTGGGTTGTGCCCCGTG"      # 31 nt
REF = (FLANK5 + "G" + "GTGGGGT" + "GTAGCT" + "AC"
       + "AG" + "CCACCAGC")                      # 57 nt
MERGED_INS = "TGAGG" + "G" + "A" + "GTGGGGT" + "TG" + "GTAGCT" + "GGG" + "AC"


def _reported_events():
    return [
        IndelEvent("I", 31, 5, "TGAGG", 25.0),
        IndelEvent("I", 32, 1, "A", 25.0),
        IndelEvent("I", 39, 2, "TG", 25.0),
        IndelEvent("I", 45, 3, "GGG", 25.0),
        IndelEvent("D", 47, 2, "", 25.0),
    ]


def test_merge_reported_allele():
    out = merge_scattered_insertions(_reported_events(), REF)
    assert len(out) == 2
    ins, dele = out
    assert ins.op == "I" and ins.ref_start == 31
    assert ins.ins_seq == MERGED_INS
    assert ins.length == 27
    assert ins.ref_end == 47          # read resumes matching at the D
    assert dele.op == "D" and dele.ref_start == 47 and dele.length == 2


def test_merge_survives_normalization():
    out = merge_scattered_insertions(
        normalize_events(_reported_events(), REF), REF)
    assert [(e.op, e.ref_start, e.length) for e in out] == \
        [("I", 31, 27), ("D", 47, 2)]
    assert out[0].ins_seq == MERGED_INS


def test_segments_render_one_insertion_then_crossed_bases():
    evs = merge_scattered_insertions(_reported_events(), REF)
    key = [(e.op, e.ref_start, e.length, e.ins_seq, e.ref_end) for e in evs]
    segs = _allele_segments(REF, 0, len(REF), key)
    assert [(s["t"], s["seq"]) for s in segs] == [
        ("m", FLANK5),
        ("i", MERGED_INS),
        ("d", "AG"),
        ("m", "CCACCAGC"),
    ]


def test_lone_insertion_not_merged():
    out = merge_scattered_insertions([IndelEvent("I", 31, 5, "TGAGG")], REF)
    assert len(out) == 1
    assert out[0].ref_end == 31 and out[0].ins_seq == "TGAGG"


def test_no_merge_across_long_matched_block():
    # second event 14 nt away: too far to be an arbitrary anchor
    evs = [IndelEvent("I", 31, 5, "TGAGG"), IndelEvent("I", 45, 1, "A")]
    out = merge_scattered_insertions(evs, REF)
    assert len(out) == 2
    assert out[0].ref_end == 31 and out[0].ins_seq == "TGAGG"
    assert out[1].ref_start == 45


def test_cluster_without_trailing_deletion():
    evs = [IndelEvent("I", 31, 5, "TGAGG"), IndelEvent("I", 35, 1, "A")]
    out = merge_scattered_insertions(evs, REF)
    assert len(out) == 1
    assert out[0].ins_seq == "TGAGG" + REF[31:35] + "A"
    assert out[0].ref_end == 35


def test_deletion_before_insertion_keeps_matched_block_5prime():
    # a deletion followed by a short matched block and an insertion does
    # NOT absorb the block into the insertion (boundary stays 5')
    evs = [IndelEvent("D", 20, 3), IndelEvent("I", 26, 2, "TT")]
    out = merge_scattered_insertions(evs, REF)
    assert [(e.op, e.ref_start, e.length) for e in out] == \
        [("D", 20, 3), ("I", 26, 2)]
    assert out[1].ref_end == 26


def test_merged_quality_is_length_weighted():
    evs = [IndelEvent("I", 31, 5, "TGAGG", 20.0),
           IndelEvent("I", 39, 1, "A", 30.0)]
    out = merge_scattered_insertions(evs, REF)
    assert out[0].mean_q == pytest.approx((20 * 5 + 30 * 1) / 6)


def test_pipeline_merges_scattered_junction(tmp_path):
    """End-to-end: minimap2 scatters the inserted sequence of a messy NHEJ
    read across short matched anchors; the alleles chart must show ONE
    insertion up to the crossed-out bases, and reads with the same repair
    must group together as a single allele."""
    rng = random.Random(20261201)
    ref = "".join(rng.choice("ACGT") for _ in range(600))

    # cas9 guide on the + strand: protospacer ref[215:235], PAM AGG at
    # ref[235:238], blunt cut at 215+17 = 232 (0-based cut position).
    ref = ref[:235] + "AGG" + ref[238:]
    guide = ref[215:235]
    cut = 232                                       # cut_pos (0-based)

    # messy NHEJ read over [220, 244): the inserted bases are anchored by
    # minimap2 to the short matched blocks of the reference, and the two
    # bases at [242, 244) are deleted (crossed out).
    ins = ("TGAGG" + ref[220] + "A" + ref[221:228] + "TG"
           + ref[228:234] + "GGG" + ref[234:242])
    edited = ref[:220] + ins + ref[244:]

    fastq = tmp_path / "muestra.fastq"
    with open(fastq, "w") as f:
        for i in range(6):
            f.write(f"@messy_{i}\n{edited}\n+\n{'I' * len(edited)}\n")
        for i in range(20):
            f.write(f"@wt_{i}\n{ref}\n+\n{'I' * len(ref)}\n")
    ref_fa = tmp_path / "ref.fa"
    with open(ref_fa, "w") as f:
        f.write(">amp\n" + ref + "\n")

    res = run_microindel_analysis(
        fastq, ref_fa, {"guide_1": guide}, tmp_path / "out",
        window=20, max_indel=50, large_del_threshold=100, min_mapq=20,
        nuclease="cas9", log=lambda m: None)

    ad = res["alleles_display"]
    assert ad, "the guide must be located and alleles produced"
    assert cut - 20 <= 220 and 244 <= cut + 20 + 2, "events inside window"
    top = max(ad[0]["alleles"], key=lambda a: a["n_reads"])
    assert top["n_reads"] == 6, "the 6 messy reads must share ONE allele"
    segs = [(s["t"], s["seq"]) for s in top["segments"]]
    kinds = [t for t, _ in segs]
    # one single insertion segment with the full junction insert (33 nt =
    # 11 inserted bases + 22 absorbed matched bases), then the crossed
    # bases of the 2-nt deletion
    assert kinds.count("i") == 1, segs
    ins_seg = [s for t, s in segs if t == "i"][0]
    assert ins_seg == ins, segs
    dels = [(t, s) for t, s in segs if t == "d"]
    assert dels == [("d", ref[242:244])], segs
