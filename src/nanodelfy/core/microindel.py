"""
Detection of microindels (1-50 nt) around Cas9 guide cut sites.

Added to NanoDel as a result INDEPENDENT from the classification of large
deletions: a structurally WT-labelled read can carry a microindel at the
cut site.

How it works:
  1. Locates each guide (20 nt, RNA or DNA) in the WT amplicon, on both
     strands and in all its copies (guides against repeated sequences,
     e.g. FRT). Cas9 cuts 3 nt upstream of the PAM (NGG): blunt cut
     between positions 17|18 of the protospacer.
  2. Aligns the reads (mappy, map-ont preset) against the WT amplicon.
     For each cut site the best alignment (primary or supplementary)
     SPANNING the site window is used.
  3. For each site and read, classifies:
         NO_INDEL     → clean window (evaluable site, no microindel)
         MICROINDEL   → >=1 I/D event of 1 to `max_indel` nt OVERLAPPING the
                        window (interval overlap, not just start position)
         OTHER_INDEL  → intermediate-size event (max_indel < size <
                        large_del_threshold) overlapping the window: a real
                        edit but outside the microindel definition
         LARGE_DEL    → the site is affected by a structural deletion
                        (>= `large_del_threshold` nt overlapping the window;
                        includes the expected FRT-FRT deletion)
         NOT_EVALUABLE→ the read does not span the full window
  4. Groups reads into ALLELES by their normalized events (left-shifted
     canonical representation in repeated contexts) and extracts the
     junction context RECONSTRUCTED from the reference (±30 nt) — labelled
     as a reconstruction, not as a direct read observation.

Interpretation caveats:
  - 1-nt indels include Nanopore sequencing noise; they are reported
    unfiltered together with the mean quality of the events.
  - Percentages are conditional on locally evaluable windows: they do not
    represent the total editing of the locus and do not add up across sites.
  - Recurrent support (>=3 reads) is a descriptive pattern analysis; it does
    not correct for noise or prove molecular independence (PCR reads).
"""
from __future__ import annotations

from collections import Counter, defaultdict
from dataclasses import dataclass, field
from pathlib import Path
from typing import List, Tuple, Dict, Optional

import mappy as mp

# CIGAR codes: 0=M 1=I 2=D 3=N 4=S 5=H 6=P 7== 8=X


def revcomp(s: str) -> str:
    return s.translate(str.maketrans("ACGTUacgtu", "TGCATgcata"))[::-1]


def _norm_guide(g: str) -> str:
    """Accepts RNA (U) or DNA (T); returns the protospacer in uppercase DNA."""
    return g.strip().upper().replace("U", "T")


# ---------------------------------------------------------------- cut sites

@dataclass
class CutSite:
    guide_label: str
    guide_seq: str            # protospacer (+ strand)
    strand: str               # '+' or '-'
    protospacer_start: int    # 0-based on the reference (+ strand)
    pam: Optional[str]        # PAM on the guide strand (NGG cas9 / TTTV cas12a)
    pam_found: bool
    cut_pos: int              # 0-based: cut BETWEEN bases cut_pos-1 and cut_pos.
                              # For staggered cuts (cas12a) it is the CENTER of
                              # the cut region (see cut_region).
    nuclease: str = "cas9"
    cut_nick_a: Optional[int] = None  # PAM-proximal nick (staggered cuts)
    cut_nick_b: Optional[int] = None  # PAM-distal nick
    mismatches: int = 0               # guide vs WT amplicon mismatches

    @property
    def cut_region(self) -> Tuple[int, int]:
        """Cut region (extreme nicks, 0-based 'between bases').

        cas9  : blunt cut → a single point (both values equal).
        cas12a: staggered cut with 5' 5-nt overhangs → nicks at 18 and
                23 nt from the PAM-proximal end of the protospacer.
        """
        if self.cut_nick_a is None or self.cut_nick_b is None:
            return (self.cut_pos, self.cut_pos)
        lo, hi = sorted((self.cut_nick_a, self.cut_nick_b))
        return (lo, hi)

    @property
    def cut_1based(self) -> str:
        lo, hi = self.cut_region
        if hi == lo:
            return f"between {lo} and {lo+1}"
        return f"between {lo+1} and {hi} ({hi-lo} nt region)"

    @property
    def site_id(self) -> str:
        return f"{self.guide_label}@{self.cut_pos}"


# Per-nuclease parameters: (expected protospacer length, PAM size, PAM
# pattern on the guide strand, PAM-proximal nick, PAM-distal nick). Nicks
# are measured in nt from the PAM-PROXIMAL end of the protospacer
# ("between bases" convention: a nick at distance d falls between bases
# d-1|d of the protospacer, 0-based p+d-1|p+d on the reference).
_NUCLEASE_SPECS: Dict[str, dict] = {
    # Cas9: blunt cut 3 nt upstream of the PAM (between 17|18 of the
    # 20-nt protospacer); NGG PAM immediately 3' of the protospacer.
    "cas9": {
        "len_expected": (20,), "pam_len": 3, "pam_pattern": r"^[ACGT]GG$",
        "nicks": (17, 17),
    },
    # Cas12a (Cpf1): staggered cut with ~5-nt 5' overhangs, nicks at 18
    # and 23 nt from the PAM (Zetsche et al. 2015); TTTV PAM (4 nt)
    # immediately 5' of the protospacer; 23-24 nt protospacer.
    "cas12a": {
        "len_expected": (23, 24), "pam_len": 4, "pam_pattern": r"^TTT[ACGT]$",
        "nicks": (18, 23),
    },
}


def _normalize_nuclease(nuclease: str) -> str:
    n = (nuclease or "cas9").strip().lower().replace("-", "").replace(" ", "")
    aliases = {"cas9": "cas9", "spcas9": "cas9", "cas12a": "cas12a",
               "cpf1": "cas12a", "ascas12a": "cas12a", "lbcas12a": "cas12a"}
    if n not in aliases:
        raise ValueError(f"Unsupported nuclease: {nuclease!r} "
                         f"(options: {', '.join(sorted(set(aliases.values())))})")
    return aliases[n]


def _find_matches_fuzzy(ref: str, guide: str, max_mm: int) -> List[tuple]:
    """0-based positions where `guide` aligns with <= max_mm mismatches.

    Searches the given strand of `ref` (for the '-' strand the revcomp of
    the guide is passed). Returns a list of (position, n_mismatches)
    sorted by position. With max_mm=0 it is an exact search.
    """
    L = len(guide)
    out = []
    if L == 0 or max_mm < 0:
        return out
    for p in range(len(ref) - L + 1):
        mm = 0
        for a, b in zip(ref[p:p + L], guide):
            if a != b:
                mm += 1
                if mm > max_mm:
                    break
        if mm <= max_mm:
            out.append((p, mm))
    return out


def locate_cut_sites(ref_seq: str, guides: Dict[str, str],
                    nuclease: str = "cas9",
                    max_mismatch: int = 1,
                    log=print) -> List[CutSite]:
    """Locates each guide in the amplicon (both strands, all copies).

    `nuclease` ("cas9" by default, or "cas12a") controls the cutting rule
    and the expected PAM:
      - cas9  : NGG PAM downstream (3'), blunt cut 3 nt upstream of the PAM.
      - cas12a: TTTV PAM upstream (5'), staggered cut with nicks at 18 and
                23 nt from the PAM-proximal end (5-nt 5' overhangs).
    For staggered cuts, `cut_pos` is the center of the cut region (the
    ±window analysis window covers it completely) and `cut_region`
    returns the two extreme nicks.

    `max_mismatch` allows allele-specific guides that differ from the WT
    amplicon in some base (0 = exact match).
    """
    nuc = _normalize_nuclease(nuclease)
    spec = _NUCLEASE_SPECS[nuc]
    L_g, pam_len, pam_pat = spec["len_expected"], spec["pam_len"], spec["pam_pattern"]
    nick_prox, nick_dist = spec["nicks"]
    import re as _re
    pam_re = _re.compile(pam_pat)

    ref = ref_seq.upper()
    sites: List[CutSite] = []
    for label, g_raw in guides.items():
        g = _norm_guide(g_raw)
        if len(g) not in L_g:
            log(f"  [WARNING] {label}: length {len(g)} nt "
                f"(expected {' or '.join(map(str, L_g))} for {nuc}); "
                f"the cutting distances of {nuc} are applied anyway")
        # ------- '+' strand: PAM downstream (cas9) or upstream (cas12a)
        for p, mm in _find_matches_fuzzy(ref, g, max_mismatch):
            if nuc == "cas9":
                pam = ref[p + len(g): p + len(g) + pam_len]
            else:  # cas12a: PAM immediately 5' of the protospacer
                pam = ref[max(0, p - pam_len): p]
            pam_ok = len(pam) == pam_len and bool(pam_re.match(pam))
            if nuc == "cas9":
                cut = p + nick_prox
                sites.append(CutSite(label, g, "+", p, pam, pam_ok, cut,
                                     nuclease=nuc, mismatches=mm))
            else:
                nick1, nick2 = p + nick_prox, p + nick_dist
                sites.append(CutSite(label, g, "+", p, pam, pam_ok,
                                    (nick1 + nick2) // 2, nuclease=nuc,
                                    cut_nick_a=nick1, cut_nick_b=nick2,
                                    mismatches=mm))
        # ------- '-' strand: mirror image (PAM at the opposite end)
        gr = revcomp(g)
        for p, mm in _find_matches_fuzzy(ref, gr, max_mismatch):
            if nuc == "cas9":
                pam = revcomp(ref[max(0, p - pam_len):p]) if p >= pam_len else ""
            else:  # cas12a: PAM downstream on the + strand (revcomp = TTTV)
                pam = revcomp(ref[p + len(g): p + len(g) + pam_len])
            pam_ok = len(pam) == pam_len and bool(pam_re.match(pam))
            if nuc == "cas9":
                cut = p + len(g) - nick_prox
                sites.append(CutSite(label, g, "-", p, pam, pam_ok, cut,
                                     nuclease=nuc, mismatches=mm))
            else:
                # nicks at nick_prox/nick_dist from the PAM-proximal end
                # (the 3' end of the protospacer in + strand coordinates)
                nick1 = p + len(g) - nick_prox
                nick2 = p + len(g) - nick_dist
                sites.append(CutSite(label, g, "-", p, pam, pam_ok,
                                    (nick1 + nick2) // 2, nuclease=nuc,
                                    cut_nick_a=nick1, cut_nick_b=nick2,
                                    mismatches=mm))
    if not sites:
        raise ValueError(
            "None of the guides is located in the WT amplicon "
            f"(mismatch tolerance: {max_mismatch}, both strands).")
    for s in sites:
        state = f"PAM {s.pam}" if s.pam_found else \
            f"NO adjacent PAM (read: {s.pam or '—'})"
        extra = "" if s.nuclease == "cas9" else f" [{s.nuclease}, staggered]"
        mm = (f", {s.mismatches} mismatch(es) vs WT"
              if s.mismatches else "")
        log(f"  · {s.site_id}: strand {s.strand}, protospacer "
            f"{s.protospacer_start + 1}-{s.protospacer_start + len(s.guide_seq)}"
            f" (1-based), {state}, cut {s.cut_1based}{extra}{mm}")
    return sites


# ---------------------------------------------------------------- events

@dataclass
class IndelEvent:
    op: str                   # 'D' or 'I'
    ref_start: int            # 0-based: D → first deleted ref base;
                              #         I → insertion right before this base
    length: int
    ins_seq: str = ""
    mean_q: Optional[float] = None
    # I only (canonical form): reference coordinate where the read resumes
    # matching AFTER the insertion. Equals ref_start when the insertion
    # absorbed nothing; greater when the canonicalization merged the short
    # matched blocks that follow it into the inserted sequence.
    ref_end: Optional[int] = None

    def __str__(self):
        if self.op == "D":
            return f"D{self.length}@{self.ref_start + 1}-{self.ref_start + self.length}"
        return f"I{self.length}@before_{self.ref_start + 1}({self.ins_seq})"


def _parse_cs_substitutions(aln):
    """Substitutions and deletions from the cs tag, in ref coords (0-based).

    Returns (subs, del_ranges, r_st, r_en):
      - subs: {ref_pos: read_base} (base in reference orientation)
      - del_ranges: list of (start, end) of deletions in the reference
    Requires aligner.map(..., cs=True).
    """
    import re as _re
    subs: Dict[int, str] = {}
    dels: List[tuple] = []
    r = aln.r_st
    if not aln.cs:
        return subs, dels, aln.r_st, aln.r_en
    for m in _re.finditer(
            r":(\d+)|\*([acgtnACGTN])([acgtnACGTN])|\+([acgtnACGTN]+)|-([acgtnACGTN]+)",
            aln.cs):
        if m.group(1) is not None:
            r += int(m.group(1))
        elif m.group(2) is not None:
            subs[r] = m.group(3).upper()
            r += 1
        elif m.group(4) is not None:
            pass                      # insertion: does not advance the reference
        elif m.group(5) is not None:
            dels.append((r, r + len(m.group(5))))
            r += len(m.group(5))
    return subs, dels, aln.r_st, aln.r_en


def cluster_allelic_backgrounds(reads_info, ref_seq: str,
                                min_alt_freq: float = 0.20,
                                min_depth: int = 10,
                                min_cluster_pct: float = 1.0,
                                log=print):
    """Groups reads by allelic background based on shared SNPs.

    `reads_info`: dict read_id → (subs, del_ranges, r_st, r_en) as returned
    by _parse_cs_substitutions.

    Process:
      1. Substitution pile-up: positions where a non-reference alternate
         base reaches frequency >= min_alt_freq with depth >= min_depth →
         candidate SNPs.
      2. Per-read vector: the read's base at each candidate SNP
         (None if the read does not cover the position or has it deleted).
      3. Greedy clustering by vector similarity (<= 25% mismatches over
         shared positions): random sequencing errors do not fragment
         the backgrounds.

    Returns None if there are no candidate SNPs (backgrounds cannot be
    separated), or a dict with:
      - snps: list of dicts {pos, ref, alt, freq}
      - background_by_read: {read_id: label}
      - clusters: [{background, n_reads, pct, snps}] sorted by size
    """
    # ------- 1) substitution pile-up
    alt_counts: Dict[int, Dict[str, int]] = {}
    for rid, (subs, dels, r_st, r_en) in reads_info.items():
        for pos, base in subs.items():
            if base != ref_seq[pos]:
                alt_counts.setdefault(pos, {}).setdefault(base, 0)
                alt_counts[pos][base] += 1
    if not alt_counts:
        return None

    def _depth(pos):
        d = 0
        for rid, (subs, dels, r_st, r_en) in reads_info.items():
            if r_st <= pos < r_en and not any(a <= pos < b for a, b in dels):
                d += 1
        return d

    candidates = []
    for pos, counts in sorted(alt_counts.items()):
        if not (0 <= pos < len(ref_seq)):
            continue
        alt_base, alt_n = max(counts.items(), key=lambda kv: kv[1])
        if alt_n < 2:
            continue
        depth = _depth(pos)
        if depth < min_depth or alt_n / depth < min_alt_freq:
            continue
        candidates.append({
            "pos": pos, "ref": ref_seq[pos], "alt": alt_base,
            "freq": round(alt_n / depth, 3), "n": alt_n, "depth": depth,
        })
    if not candidates:
        return None
    positions = [c["pos"] for c in candidates]

    # ------- 2) per-read vector
    def _vector(rid):
        subs, dels, r_st, r_en = reads_info[rid]
        v = []
        for pos in positions:
            if pos in subs:
                v.append(subs[pos])
            elif not (r_st <= pos < r_en) or any(
                    a <= pos < b for a, b in dels):
                v.append(None)
            else:
                v.append(ref_seq[pos])
        return tuple(v)

    vectors = {}
    for rid in reads_info:
        vectors.setdefault(_vector(rid), []).append(rid)

    n_reads = len(reads_info)
    min_shared = max(2, int(0.4 * len(positions)))
    min_cluster = max(3, int(min_cluster_pct / 100 * n_reads))

    # ------- 3) greedy clustering by vector similarity
    clusters = []   # [(seed_vector, [read_ids])]
    for v, rids in sorted(vectors.items(), key=lambda kv: -len(kv[1])):
        best = None
        for seed, members in clusters:
            shared = [i for i in range(len(positions))
                      if v[i] is not None and seed[i] is not None]
            if len(shared) < min_shared:
                continue
            mm = sum(1 for i in shared if v[i] != seed[i])
            if mm / len(shared) <= 0.25 and (best is None or mm < best[1]):
                best = (seed, mm)
        if best is None:
            clusters.append((v, list(rids)))
        else:
            best_idx = [i for i, c in enumerate(clusters)
                        if c[0] == best[0]][0]
            clusters[best_idx][1].extend(rids)

    # ------- 4) labelling; tiny clusters → noise
    clusters.sort(key=lambda c: -len(c[1]))
    background_by_read: Dict[str, str] = {}
    cluster_rows = []
    n_noise = 0
    for i, (v, rids) in enumerate(clusters):
        if len(rids) < min_cluster:
            n_noise += len(rids)
            for rid in rids:
                background_by_read[rid] = "background_noise"
            continue
        label = f"background_{i + 1:02d}"
        snps = ", ".join(
            f"{c['pos'] + 1}{c['ref']}>{v[k]}"
            for k, c in enumerate(candidates) if v[k] not in (None, c["ref"]))
        cluster_rows.append({
            "background": label,
            "n_reads": len(rids),
            "pct": round(100 * len(rids) / n_reads, 2),
            "background_snps": sum(1 for k, c in enumerate(candidates)
                                   if v[k] not in (None, c["ref"])),
            "snps": snps,
        })
        for rid in rids:
            background_by_read[rid] = label
    if n_noise:
        cluster_rows.append({
            "background": "background_noise", "n_reads": n_noise,
            "pct": round(100 * n_noise / n_reads, 2),
            "background_snps": "", "snps": "reads without a clear background",
        })
    log(f"  · allelic backgrounds: {len(candidates)} candidate SNP(s), "
        f"{len(cluster_rows)} background(s) (freq threshold >= {min_alt_freq}, "
        f"depth >= {min_depth})")
    return {
        "snps": candidates,
        "clusters": cluster_rows,
        "background_by_read": background_by_read,
    }


def _oriented_fragment(aln, seq: str, qual: Optional[str]):
    """
    Read fragment in the alignment orientation:
      - + strand : seq[q_st:q_en]
      - − strand : revcomp of that fragment (and reversed quality)
    mappy's CIGAR starts at q_st (no soft clips), so the CIGAR walk must
    run on this fragment from qpos=0.
    """
    if aln.strand == 1:
        frag = seq[aln.q_st:aln.q_en]
        fqual = qual[aln.q_st:aln.q_en] if qual else None
    else:
        frag = revcomp(seq[aln.q_st:aln.q_en])
        fqual = qual[aln.q_st:aln.q_en][::-1] if qual else None
    return frag, fqual


def _extract_events(aln, frag: str, fqual: Optional[str]):
    """I/D events with 0-based ref coordinates, on the oriented fragment."""
    events: List[IndelEvent] = []
    m_blocks: List[Tuple[int, int]] = []
    ref = aln.r_st
    qpos = 0
    for length, op in aln.cigar:
        if op in (0, 7, 8):
            m_blocks.append((ref, ref + length))
            ref += length
            qpos += length
        elif op == 1:
            mq = None
            if fqual:
                qs = [ord(c) - 33 for c in fqual[qpos:qpos + length]]
                mq = sum(qs) / len(qs) if qs else None
            events.append(IndelEvent("I", ref, length,
                                     frag[qpos:qpos + length], mq))
            qpos += length
        elif op in (2, 3):
            events.append(IndelEvent("D", ref, length))
            ref += length
    return events, m_blocks


def _deletion_flank_q(fqual: Optional[str], ev_start_in_frag: int,
                      frag_len: int, n: int = 2) -> Optional[float]:
    """Mean quality of ~n bases of the aligned fragment next to the deletion."""
    if not fqual:
        return None
    lo = max(0, ev_start_in_frag - n // 2)
    hi = min(frag_len, ev_start_in_frag + (n + 1) // 2)
    qs = [ord(c) - 33 for c in fqual[lo:hi]]
    return sum(qs) / len(qs) if qs else None


def _locate_in_fragment(aln, ref_pos: int) -> Optional[int]:
    """0-based position of ref_pos within the aligned fragment."""
    ref = aln.r_st
    qpos = 0
    for length, op in aln.cigar:
        if op in (0, 7, 8):
            if ref <= ref_pos < ref + length:
                return qpos + (ref_pos - ref)
            ref += length
            qpos += length
        elif op == 1:
            # the insertion consumes query (fragment) but not reference
            qpos += length
        elif op in (2, 3):
            if ref <= ref_pos < ref + length:
                return qpos   # falls inside the D: left edge
            ref += length
    return None


# ---------------------------------------------------------------- normalization

def normalize_events(events: List[IndelEvent], ref_seq: str) -> List[IndelEvent]:
    """
    Canonical representation of each event in repeated contexts, so that
    equivalent indels group into the same allele. When the exact position
    of an indel is ambiguous (e.g. one deleted base inside an "ATATAT"
    run could be attributed to either side), the 3'-most possible position
    is chosen: the ambiguous base stays on the 5' side of the deletion
    (kept), and the deletion is drawn as close as possible to (or inside)
    the downstream cut region.
    """
    out = []
    for ev in events:
        if ev.op == "D":
            s, L = ev.ref_start, ev.length
            while s + L < len(ref_seq) and ref_seq[s] == ref_seq[s + L]:
                s += 1
            out.append(IndelEvent("D", s, L, "", ev.mean_q))
        else:  # I
            pos, S = ev.ref_start, ev.ins_seq
            while pos < len(ref_seq) and S and S[0] == ref_seq[pos]:
                S = S[1:] + S[0]
                pos += 1
            out.append(IndelEvent("I", pos, ev.length, S, ev.mean_q))
    return out


# Matched reference block absorbed into a junction insertion when it
# separates an insertion from the next indel event (anything longer is
# reliable evidence of retention and stays black).
_MERGE_MAX_GAP = 10


def merge_scattered_insertions(events: List[IndelEvent], ref_seq: str,
                                max_gap: int = _MERGE_MAX_GAP
                                ) -> List[IndelEvent]:
    """Canonical form of a messy NHEJ junction.

    When an insertion is followed by further indel events separated only
    by SHORT matched blocks, the aligner has simply anchored pieces of an
    inserted sequence wherever it found local matches: the split is
    arbitrary and two alignments of the same repair can be scattered
    differently. All events from the first insertion up to the next
    deletion (the crossed-out bases) - or up to a matched block longer
    than ``max_gap`` - are merged into ONE insertion whose sequence
    includes the interleaved matched bases. The deletion that closes the
    cluster is kept as a separate event (crossed-out bases).

    The merged insertion records in ``ref_end`` the reference coordinate
    where the read resumes matching, so the renderer skips the absorbed
    reference bases (they are shown inside the blue insertion, not again
    as black).
    """
    evs = sorted(events, key=lambda e: (e.ref_start, 0 if e.op == "I" else 1))
    out: List[IndelEvent] = []
    cur: Optional[IndelEvent] = None   # insertion being merged into
    cursor = 0                          # ref position after the last piece
    q_sum = 0.0                         # weighted mean quality accumulator
    q_w = 0

    def _close(ref_end: int):
        cur.length = len(cur.ins_seq)
        cur.mean_q = (q_sum / q_w) if q_w else None
        cur.ref_end = ref_end
        out.append(cur)

    for ev in evs:
        if cur is not None:
            gap = ev.ref_start - cursor
            if 0 <= gap <= max_gap:
                # absorb the matched block between the events
                cur.ins_seq += ref_seq[cursor:ev.ref_start]
                if ev.op == "I":
                    if ev.mean_q is not None:
                        q_sum += ev.mean_q * ev.length
                        q_w += ev.length
                    cur.ins_seq += ev.ins_seq
                    cursor = ev.ref_start
                    continue
                # a deletion closes the cluster: crossed-out bases stay
                _close(ev.ref_start)
                cur = None
                out.append(IndelEvent("D", ev.ref_start, ev.length, "",
                                      ev.mean_q))
                cursor = ev.ref_start + ev.length
                continue
            _close(cursor)
            cur = None
        if ev.op == "I":
            cur = IndelEvent("I", ev.ref_start, ev.length, ev.ins_seq,
                             ev.mean_q)
            q_sum = (ev.mean_q or 0) * ev.length
            q_w = ev.length if ev.mean_q is not None else 0
            cursor = ev.ref_start
        else:
            out.append(IndelEvent("D", ev.ref_start, ev.length, "",
                                  ev.mean_q))
            cursor = ev.ref_start + ev.length
    if cur is not None:
        _close(cursor)
    return out


# ---------------------------------------------------------------- classification

CATEGORIES = ["NO_INDEL", "MICROINDEL", "OTHER_INDEL", "LARGE_DEL",
              "NOT_EVALUABLE"]


@dataclass
class SiteCall:
    site: CutSite
    category: str
    events: List[IndelEvent] = field(default_factory=list)
    large_events: List[IndelEvent] = field(default_factory=list)
    reason: str = ""


def call_site(site: CutSite, aln, events: List[IndelEvent],
              m_blocks: List[Tuple[int, int]], fqual: Optional[str],
              frag_len: int, window: int, large_del_threshold: int,
              min_mapq: int, max_indel: int) -> SiteCall:
    """
    Window = CLOSED interval [lo, hi] with lo = cut-window, hi = cut+window
    (both ends included):
      - a deletion counts as inside if it OVERLAPS the interval: it starts
        at a position <= hi and ends (start+length) > lo (it may start
        before the window and enter it, and it may start exactly at hi);
      - an insertion at position p (between bases p-1 and p) is inside
        if lo <= p <= hi.
    If the window contains a microindel (<= max_indel) AND ALSO an
    intermediate event (> max_indel, < large_del_threshold), BOTH are
    kept in the call (the intermediate one is not silently dropped); the
    read counts once in the microindel numerator.
    """
    lo = site.cut_pos - window
    hi = site.cut_pos + window
    if aln.mapq < min_mapq:
        return SiteCall(site, "NOT_EVALUABLE",
                        reason=f"MAPQ {aln.mapq} < {min_mapq}")
    span_start = aln.r_st
    span_end = m_blocks[-1][1] if m_blocks else aln.r_st
    # the window is CLOSED [lo, hi]: the read must CONTAIN base hi;
    # r_en is exclusive (first base not covered) → require span_end > hi
    if not (span_start <= lo and span_end > hi):
        return SiteCall(site, "NOT_EVALUABLE",
                        reason="the read does not span the full window")

    def d_overlaps(ev):
        # right-inclusive window: a deletion STARTING exactly at hi
        # (cut+window) still counts as inside
        return (ev.op == "D" and ev.ref_start <= hi
                and (ev.ref_start + ev.length) > lo)

    # Structural deletion affecting the site (keeps associated microindels)
    large = [ev for ev in events if d_overlaps(ev)
             and ev.length >= large_del_threshold]
    if large:
        small = [ev for ev in events
                 if ev.op != "D" or not d_overlaps(ev)
                 or ev.length < large_del_threshold]
        small = [e for e in small if (e.op == "D" and d_overlaps(e))
                 or (e.op == "I" and lo <= e.ref_start <= hi)]
        return SiteCall(site, "LARGE_DEL", events=small, large_events=large,
                        reason="; ".join(f"deletion {e.length} nt" for e in large))

    # Microindels / intermediate events overlapping the window
    inside_d = [ev for ev in events if d_overlaps(ev)]
    inside_i = [ev for ev in events
                if ev.op == "I" and lo <= ev.ref_start <= hi]
    inside = inside_d + inside_i
    for ev in inside:
        if ev.op == "D" and ev.mean_q is None and fqual:
            fp = _locate_in_fragment(aln, ev.ref_start)
            if fp is not None:
                ev.mean_q = _deletion_flank_q(fqual, fp, frag_len)
    micro = [ev for ev in inside if ev.length <= max_indel]
    mid = [ev for ev in inside if max_indel < ev.length]
    if micro:
        # The microindel rules the category, but intermediate events
        # (> max_indel) overlapping the window are KEPT in the output:
        # they are part of the allele and are not silently dropped.
        reason = ""
        if mid:
            reason = ("plus intermediate event > %d nt: %s"
                      % (max_indel, "; ".join(
                          f"{'DEL' if e.op == 'D' else 'INS'}{e.length} nt"
                          for e in mid)))
        return SiteCall(site, "MICROINDEL", events=inside, reason=reason)
    if mid:
        return SiteCall(site, "OTHER_INDEL", events=mid,
                        reason="; ".join(
                            f"{'DEL' if e.op == 'D' else 'INS'}{e.length} nt "
                            f"(> {max_indel})" for e in mid))
    return SiteCall(site, "NO_INDEL")


# ---------------------------------------------------------------- main analysis

def _allele_segments(ref_seq: str, lo: int, hi: int,
                     evs: list) -> List[dict]:
    """Segments the reference window [lo, hi) according to the events of an
    allele, to draw the alignment on the web.

    Returns a list of ordered segments:
        {"t": "m", "seq": ...} bases shared with the reference
        {"t": "d", "seq": ...} reference bases DELETED in the read
        {"t": "i", "seq": ...} INSERTED bases (not in the reference)

    Insertions whose 5th field ``ref_end`` is greater than their position
    have absorbed short matched blocks into their sequence (messy NHEJ
    junction canonicalization): those reference bases are drawn inside
    the blue insertion, not again as a black block.
    """
    segs: List[dict] = []
    cursor = lo
    # events arrive as 5-tuples (op, rpos, length, ins, ref_end) from the
    # allele canonicalization, or as legacy 4-tuples from the large
    # deletion junction patterns (no absorbed reference bases there)
    evs = [e if len(e) > 4 else (e[0], e[1], e[2], e[3], None) for e in evs]
    for op, rpos, length, ins, ref_end in sorted(
            evs, key=lambda e: (e[1], 0 if e[0] == "I" else 1)):
        if op == "D":
            a, b = max(lo, rpos), min(hi, rpos + length)
            if b > a:
                if rpos > cursor:
                    segs.append({"t": "m", "seq": ref_seq[cursor:rpos]})
                segs.append({"t": "d", "seq": ref_seq[a:b]})
                cursor = b
        elif op == "I" and lo <= rpos <= hi:
            if rpos > cursor:
                segs.append({"t": "m", "seq": ref_seq[cursor:rpos]})
            segs.append({"t": "i", "seq": ins or ""})
            # merged insertion: the reference bases it absorbed are shown
            # inside the blue sequence, not again as a black block
            cursor = max(cursor, ref_end if ref_end is not None else rpos)
    if cursor < hi:
        segs.append({"t": "m", "seq": ref_seq[cursor:hi]})
    return segs


def run_microindel_analysis(
    fastq_gz: Path,
    ref_fa: Path,
    guides: Dict[str, str],
    out_prefix: Path,
    window: int = 20,
    max_indel: int = 50,
    large_del_threshold: int = 100,
    min_mapq: int = 20,
    threads: int = 4,
    nuclease: str = "cas9",
    guide_max_mismatch: int = 1,
    snp_min_alt_freq: float = 0.20,
    snp_min_depth: int = 10,
    log=print,
) -> dict:
    """Runs the analysis and writes the three TSV tables."""
    import pandas as pd

    aligner = mp.Aligner(str(ref_fa), preset="map-ont", n_threads=threads,
                        best_n=5, bw=2000, bw_long=2000)
    if not aligner:
        raise RuntimeError(f"Could not index {ref_fa}")
    ref_name = aligner.seq_names[0]
    ref_seq = aligner.seq(ref_name).upper()

    log(f"  · locating guides in {ref_name} ({len(ref_seq)} nt; "
        f"tolerance {guide_max_mismatch} mismatch(es))")
    sites = locate_cut_sites(ref_seq, guides, nuclease=nuclease,
                             max_mismatch=guide_max_mismatch, log=log)
    by_id = {s.site_id: s for s in sites}

    per_read_rows = []
    allele_counter: Counter = Counter()
    allele_reads: Dict[tuple, List[str]] = defaultdict(list)
    site_stats = {s.site_id: Counter() for s in sites}
    n_reads = 0
    reads_snp_info: Dict[str, tuple] = {}   # for allelic backgrounds (cs tag)

    for name, seq, qual in mp.fastx_read(str(fastq_gz), read_comment=False):
        n_reads += 1
        hits = list(aligner.map(seq, cs=True, MD=False))
        if not hits:
            for s in sites:
                per_read_rows.append({
                    "read_id": name, "site": s.site_id,
                    "category": "NOT_EVALUABLE", "reason": "no alignment",
                    "n_events": 0, "events": "", "large_events": "",
                    "allele": "", "max_indel_nt": 0, "events_mean_q": "",
                })
                site_stats[s.site_id]["NOT_EVALUABLE"] += 1
            continue

        # Allelic background: substitutions of the read's best alignment
        best = max(hits, key=lambda h: h.mlen)
        reads_snp_info[name] = _parse_cs_substitutions(best)

        # For each site: the best alignment SPANNING the window; if none
        # spans it, the longest one (to justify NOT_EVALUABLE).
        # If SEVERAL alignments span the window and disagree about whether
        # there is an event inside (chimeric reads with duplicated flanks),
        # the site is marked NOT_EVALUABLE instead of choosing arbitrarily.
        for s in sites:
            lo, hi = s.cut_pos - window, s.cut_pos + window
            # CLOSED window [lo, hi]: r_en is exclusive → require r_en > hi
            covering = [h for h in hits
                        if h.r_st <= lo and h.r_en > hi
                        and h.mapq >= min_mapq]
            discordant = False
            if len(covering) > 1:
                patterns = []
                for h in covering:
                    frag_h, fq_h = _oriented_fragment(h, seq, qual)
                    evs_h, _ = _extract_events(h, frag_h, fq_h)
                    inside_h = [e for e in evs_h if (
                        (e.op == "D" and e.ref_start <= hi
                         and e.ref_start + e.length > lo)
                        or (e.op == "I" and lo <= e.ref_start <= hi))]
                    patterns.append(tuple(sorted(
                        (e.op, e.ref_start, e.length, e.ins_seq, e.ref_end)
                        for e in merge_scattered_insertions(
                            normalize_events(inside_h, ref_seq), ref_seq))))
                if len(set(patterns)) > 1:
                    discordant = True
            if discordant:
                per_read_rows.append({
                    "read_id": name, "site": s.site_id,
                    "category": "NOT_EVALUABLE",
                    "reason": "discordant alignments within the window: " + repr(patterns),
                    "n_events": 0, "events": "", "large_events": "",
                    "allele": "", "max_indel_nt": 0,
                    "events_mean_q": "",
                })
                site_stats[s.site_id]["NOT_EVALUABLE"] += 1
                continue
            aln = max(covering or hits, key=lambda h: h.mlen)
            frag, fqual = _oriented_fragment(aln, seq, qual)
            events, m_blocks = _extract_events(aln, frag, fqual)
            call = call_site(s, aln, events, m_blocks, fqual, len(frag),
                             window, large_del_threshold, min_mapq, max_indel)
            st = site_stats[s.site_id]
            st[call.category] += 1
            if call.category == "MICROINDEL" and call.events:
                evs = merge_scattered_insertions(
                    normalize_events(call.events, ref_seq), ref_seq)
                key = tuple((e.op, e.ref_start, e.length, e.ins_seq,
                             e.ref_end) for e in evs)
                allele_counter[(s.site_id, key)] += 1
                allele_reads[(s.site_id, key)].append(name)
                max_len = max((e.length for e in evs), default=0)
                mqs = [e.mean_q for e in evs if e.mean_q is not None]
                per_read_rows.append({
                    "read_id": name, "site": s.site_id,
                    "category": call.category,
                    "reason": call.reason,
                    "n_events": len(evs),
                    "events": "; ".join(str(e) for e in evs),
                    "large_events": "; ".join(str(e) for e in call.large_events),
                    "allele": f"{s.site_id}|{key}",
                    "max_indel_nt": max_len,
                    "events_mean_q": f"{sum(mqs)/len(mqs):.1f}" if mqs else "",
                })
            elif call.category in ("MICROINDEL", "LARGE_DEL", "OTHER_INDEL"):
                # LARGE_DEL / OTHER_INDEL: ALWAYS serialize the events
                # (large and small) so they are not silently lost
                evs = normalize_events(call.events, ref_seq) if call.events else []
                max_len = max((e.length for e in evs), default=0)
                mqs = [e.mean_q for e in evs if e.mean_q is not None]
                per_read_rows.append({
                    "read_id": name, "site": s.site_id,
                    "category": call.category,
                    "reason": call.reason,
                    "n_events": len(evs),
                    "events": "; ".join(str(e) for e in evs),
                    "large_events": "; ".join(str(e) for e in call.large_events),
                    "allele": "",
                    "max_indel_nt": max_len,
                    "events_mean_q": f"{sum(mqs)/len(mqs):.1f}" if mqs else "",
                })
            else:
                per_read_rows.append({
                    "read_id": name, "site": s.site_id,
                    "category": call.category, "reason": call.reason,
                    "n_events": 0, "events": "", "large_events": "",
                    "allele": "", "max_indel_nt": 0, "events_mean_q": "",
                })

    # --- Allelic backgrounds by shared SNPs (the phase of microindels
    # --- over the allele of origin when the patient is heterozygous).
    backgrounds = None
    if reads_snp_info:
        backgrounds = cluster_allelic_backgrounds(
            reads_snp_info, ref_seq,
            min_alt_freq=snp_min_alt_freq, min_depth=snp_min_depth,
            log=log)

    df_read = pd.DataFrame(per_read_rows)
    if not df_read.empty:
        if backgrounds:
            df_read["allelic_background"] = (
                df_read["read_id"].map(backgrounds["background_by_read"])
                .fillna("no_alignment"))
        else:
            df_read["allelic_background"] = "no_SNPs"
    if backgrounds:
        pd.DataFrame(backgrounds["clusters"]).to_csv(
            f"{out_prefix}.allelic_backgrounds.tsv", sep="\t", index=False)
    df_read.to_csv(f"{out_prefix}.microindels_per_read.tsv", sep="\t",
                   index=False)

    # --- Per-site summary
    rows = []
    for s in sites:
        st = site_stats[s.site_id]
        ev = st["NO_INDEL"] + st["MICROINDEL"]
        rows.append({
            "site": s.site_id,
            "guide": s.guide_label,
            "strand": s.strand,
            "cut_1based": s.cut_1based,
            "cut_pos_0based": s.cut_pos,
            "guide_vs_WT_mismatches": s.mismatches,
            "total_reads": n_reads,
            "unaligned_or_not_evaluable": st["NOT_EVALUABLE"],
            "site_removed_by_large_deletion": st["LARGE_DEL"],
            "other_intermediate_indel": st["OTHER_INDEL"],
            "evaluable": ev,
            "no_microindel": st["NO_INDEL"],
            "with_microindel": st["MICROINDEL"],
            "pct_microindel_of_evaluable": (
                f"{100 * st['MICROINDEL'] / ev:.2f}" if ev else "n/a"),
        })
    df_sum = pd.DataFrame(rows)
    df_sum.to_csv(f"{out_prefix}.microindels_summary.tsv", sep="\t",
                  index=False)

    # --- Alleles + junction context RECONSTRUCTED from the reference
    allele_rows = []
    allele_ids: Dict[tuple, str] = {}
    for (site_id, key), n in allele_counter.most_common():
        s = by_id[site_id]
        evs = list(key)
        allele_ids[(site_id, key)] = f"{site_id}|allele_{len(allele_ids) + 1:03d}"
        lo = max(0, s.cut_pos - 30)
        hi = min(len(ref_seq), s.cut_pos + 30)
        ref_win = ref_seq[lo:hi]
        segs = _allele_segments(ref_seq, lo, hi, evs)
        # compatibility with the previous format ("[seq]" for insertions)
        read_win_txt = "".join(
            t["seq"] if t["t"] != "i" else f"[{t['seq']}]"
            for t in (segs or [{"t": "m", "seq": ref_win}]))
        ev_total = site_stats[site_id]['NO_INDEL'] + site_stats[site_id]['MICROINDEL']
        allele_rows.append({
            "allele": allele_ids[(site_id, key)],
            "site": site_id,
            "n_reads": n,
            "pct_of_evaluable": f"{100 * n / ev_total:.2f}" if ev_total else "n/a",
            "events": "; ".join(
                f"{'DEL' if op == 'D' else 'INS'}{length}nt@ref{rpos + 1}"
                for op, rpos, length, ins, ref_end in evs),
            "insertion_sequence": " | ".join(
                ins for op, rpos, length, ins, ref_end in evs if op == "I"),
            "ref_context_(cut±30)": ref_win,
            "RECONSTRUCTED_from_ref_context_(cut±30)": read_win_txt,
            "read_ids": ",".join(allele_reads[(site_id, key)][:20]),
        })
    df_alleles = pd.DataFrame(allele_rows)
    df_alleles.to_csv(f"{out_prefix}.microindels_alleles.tsv", sep="\t",
                      index=False)

    # --- Recurrent alleles per site, ready for the web sequence chart
    # (top 8 with support >= 3 reads; includes segments to draw the
    # alignment against the reference).
    alleles_display: List[dict] = []
    for site_id in [s.site_id for s in sites]:
        site_rows = [r for r in allele_rows if r["site"] == site_id]
        site_rows.sort(key=lambda r: -r["n_reads"])
        top = [r for r in site_rows if r["n_reads"] >= 3][:8]
        if not top:
            continue
        s = by_id[site_id]
        lo = max(0, s.cut_pos - 30)
        hi = min(len(ref_seq), s.cut_pos + 30)
        alleles_display.append({
            "site": site_id,
            "cut_1based": s.cut_1based,
            "ref": ref_seq[lo:hi],
            "cut_rel": s.cut_pos - lo,     # cut position within the window
            # guide protospacer and cut span (0-based, within the window),
            # so the page can highlight them on the reference row
            "guide_rel": s.protospacer_start - lo,
            "guide_len": len(s.guide_seq),
            "guide_strand": s.strand,
            "cut_span_rel": ([s.cut_pos - lo, s.cut_pos - lo + 1]
                             if s.cut_region[0] == s.cut_region[1]
                             else [s.cut_region[0] - lo, s.cut_region[1] - lo]),
            "alleles": [
                {"allele": r["allele"].split("|")[-1], "n_reads": r["n_reads"],
                 "pct": r["pct_of_evaluable"], "events": r["events"],
                 "segments": _allele_segments(
                     ref_seq, lo, hi,
                     [k for (sid, k), aid in allele_ids.items()
                      if sid == site_id and aid == r["allele"]][0])}
                for r in top],
        })

    # Re-label the "allele" column with short ids
    if not df_read.empty:
        df_read["allele"] = df_read["allele"].replace(
            {f"{sid}|{k}": aid for (sid, k), aid in allele_ids.items()})
        df_read.to_csv(f"{out_prefix}.microindels_per_read.tsv", sep="\t",
                       index=False)

    # --- Haplotypes: combination of the calls of ALL cut sites on the
    # --- SAME read (cis/trans phase across sites).
    # Only reads evaluable (NO_INDEL or MICROINDEL) at all sites enter;
    # reads with a large deletion or not evaluable at some site are
    # excluded from the haplotype count.
    hap_rows: list = []
    n_hap_reads = 0
    hap_file = None
    if len(sites) > 1 and not df_read.empty:
        df_hap = df_read[df_read["category"].isin(["NO_INDEL", "MICROINDEL"])]
        if not df_hap.empty:
            sites_per_read = df_hap.groupby("read_id")["site"].nunique()
            full_reads = sites_per_read[
                sites_per_read == len(sites)].index
            n_hap_reads = len(full_reads)
            if n_hap_reads:
                per_read: Dict[str, list] = {}
                for _, r in df_hap[df_hap["read_id"].isin(full_reads)] \
                        .iterrows():
                    bg = (r.get("allelic_background")
                          if isinstance(r.get("allelic_background"), str)
                          else None) or "no_background"
                    per_read.setdefault(r["read_id"], []).append(
                        (bg, r["site"], r["category"], r["allele"]))
                combo_counts = Counter(
                    (v[0][0], tuple(sorted(x[1:] for x in v)))
                    for v in per_read.values())
                for i, (combo, n) in enumerate(combo_counts.most_common(), 1):
                    bg, calls = combo
                    row = {
                        "haplotype": f"hap_{i:03d}",
                        "allelic_background": bg,
                        "n_reads": n,
                        "pct_of_phasable": round(
                            100 * n / n_hap_reads, 2),
                    }
                    for site, cat, allele in calls:
                        row[site] = (
                            allele if cat == "MICROINDEL" and allele
                            else "no_indel" if cat == "NO_INDEL"
                            else cat)
                    hap_rows.append(row)
                hap_file = f"{out_prefix}.microindels_haplotypes.tsv"
                pd.DataFrame(hap_rows).to_csv(hap_file, sep="\t",
                                              index=False)
                log(f"  · haplotypes: {n_hap_reads} phasable reads across "
                    f"{len(sites)} sites, {len(hap_rows)} combinations "
                    f"(cis/trans)")

    # Numerator/denominator coherence check
    for s in sites:
        st = site_stats[s.site_id]
        total_calls = sum(st.values())
        assert total_calls == n_reads, \
            f"{s.site_id}: {total_calls} calls != {n_reads} reads"

    log(f"  · microindels: {n_reads} reads, {len(sites)} sites, "
        f"{sum(1 for r in per_read_rows if r['category'] == 'MICROINDEL')} "
        f"calls with a microindel")

    # Requested guides NOT located in the WT amplicon: an explicit warning
    # is issued (previously they were silently omitted with only a note
    # buried in the log).
    found = {s.guide_label for s in sites}
    not_found = [lbl for lbl in guides if lbl not in found]
    for lbl in not_found:
        log(f"  [WARNING] Guide '{lbl}' is NOT located in the WT amplicon: "
            f"it is omitted from the microindel analysis. Check that the "
            f"sequence matches the wild-type allele (not the edited one) "
            f"and that it does not span the deletion junction.")

    # Read IDs with a microindel at any guide cut: consumed by the
    # classification summary (MICROINDEL / EDITED_TOTAL rows); removed
    # from the dict before serializing the result (internal, not in the JSON)
    micro_ids = sorted(set(df_read["read_id"][df_read["category"] == "MICROINDEL"])
                       ) if not df_read.empty else []

    return {
        "n_reads": n_reads,
        "n_sites": len(sites),
        "sites": [s.site_id for s in sites],
        "microindel_read_ids": micro_ids,
        "alleles_display": alleles_display,
        "guides_not_found": not_found,
        "summary": df_sum.to_dict("records"),
        "haplotypes": {
            "n_phasable": n_hap_reads,
            "rows": hap_rows,
        },
        "allelic_backgrounds": (
            {"n_snps": len(backgrounds["snps"]), "snps": backgrounds["snps"],
             "clusters": backgrounds["clusters"]}
            if backgrounds else None
        ),
        "files": {
            "per_read": f"{out_prefix}.microindels_per_read.tsv",
            "summary": f"{out_prefix}.microindels_summary.tsv",
            "alleles": f"{out_prefix}.microindels_alleles.tsv",
            **({"haplotypes": hap_file} if hap_file else {}),
            **({"backgrounds": f"{out_prefix}.allelic_backgrounds.tsv"} if backgrounds else {}),
        },
    }


def parse_guides(text: str) -> Dict[str, str]:
    """
    Parses the form/server text: one guide per line.
      - 'ACGT...ACGT'                  → automatic label guide_1…
      - 'my_label: ACGT...ACGT'        → custom label
      - 'my_label<TAB>ACGT...ACGT'
    Accepts RNA (U) or DNA (T).
    """
    guides: Dict[str, str] = {}
    for i, line in enumerate(text.splitlines(), 1):
        line = line.strip()
        if not line or line.startswith("#"):
            continue
        if ":" in line:
            label, seq = line.split(":", 1)
            label = label.strip() or f"guide_{i}"
        elif "\t" in line:
            label, seq = line.split("\t", 1)
            label = label.strip() or f"guide_{i}"
        else:
            label, seq = f"guide_{i}", line
        seq = _norm_guide(seq.strip().replace(" ", ""))
        if seq:
            guides[label] = seq
    return guides
