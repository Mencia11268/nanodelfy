# Changelog

Format based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).
Versioning [SemVer](https://semver.org/).

## [1.3.2] — 2026-12-01

### Changed

- "Recurrent indels per guide: sequence" chart: messy NHEJ junctions are
  now canonicalized. When an insertion is followed by further indel
  events separated only by short matched blocks (≤10 nt), the aligner
  had simply anchored pieces of the inserted sequence wherever it found
  local matches; now everything from the first inserted base up to the
  crossed-out bases of the next deletion is merged into ONE insertion
  (the interleaved matched bases are absorbed into the blue sequence),
  and the deletion is kept as a separate crossed-out event. Reads with
  the same repair group into the same allele regardless of how the
  aligner split them.

### Added

- Classification summary and "Chart: class distribution": two new rows —
  MICROINDEL (reads with microindels at a guide cut, without a large
  deletion or inversion) and EDITED_TOTAL (any edit: deletions +
  inversions + microindels), both drawn in the chart. The microindel
  analysis now runs before the classification so that its reads can be
  folded into the summary; EDITED_ANY is relabelled "Any large edit
  (deletion + inversion)" and keeps its previous value. The class codes
  in the TSV/JSON files are unchanged.

- "Recurrent indels per guide: sequence" chart: the reference row now marks
  the guide protospacer (violet underline) and the cut position — or the
  5-nt cut region for staggered cas12a cuts — highlighted in yellow.

### Changed

- Results page: WT is displayed as "Unedited" (and WT_PARTIAL /
  WT_TRUNCATED / WT_ANY accordingly, "Sin editar" with the page in
  Spanish) in the classification table, the class-distribution chart
  and the sample comparison. Only the displayed labels change; the
  class codes in the TSV/JSON files keep their names.

- Indel position normalization now resolves ambiguous indels (e.g. one
  deleted base inside an "ATATAT" repeat, attributable to either side) at
  their 3'-most possible position instead of the 5'-most one. Previously
  the aligner's left-alignment was kept, so such deletions were drawn a few
  bases before the cut; now the ambiguous bases stay on the 5' side of the
  deletion and the deletion is drawn as close as possible to (or inside)
  the downstream cut region. Equivalent indels still group into the same
  allele.

- "Recurrent deletions: junction sequence" chart: short matched sequences
  between two deletions at a junction (a small flank deletion on one side
  and the large deletion on the other) are now reported as an NHEJ
  junction insertion (blue) instead of drawn as matched reference bases
  (black). At such a junction the read is identical either way, but the
  aligner's anchoring is arbitrary, so the insertion is the informative
  interpretation. The ambiguous boundary base — attributable to either the
  5' flank or the insertion — stays on the 5' side (black), exactly as in
  the microindels chart, and the reference positions of the inserted bases
  join the deleted region (the bar grows accordingly). Because the
  grouping key now contains the observed insertion sequence, reads that
  the old key lumped into one group (it ignored those bases) split into
  one group per observed insertion form, each still subject to the
  6-read display threshold.

- The same 3'-most placement now applies to large deletions: the junction
  cluster (the bar of the "Recurrent deletions: junction sequence" chart)
  is shifted to its rightmost possible position while the read sequence
  is unchanged (microhomology at the junction, e.g. the repeated FRT
  core), and the junction insertion rotates with it when it can absorb
  the moved base. Reads that used to show the deletion starting a few
  bases before the cut now show it at (or as close as possible to) the
  downstream cut. Junction grouping is preserved: the cluster interval
  was never part of the grouping key, and the cluster's own CIGAR
  operations are now excluded from the flank events.

### Fixed

- Results page: in samples with allelic backgrounds, a JavaScript error
  (`job is not defined`) interrupted the rendering of the microindels bar
  chart and the "Recurrent indels per guide: sequence" alignment, so both
  disappeared from the output (the per-site table was still shown). The
  job parameters are now read from the stored job and each chart renders
  independently, so one failing section can no longer hide the others.

## [1.3.1] — 2026-11-30

### Changed

- "Recurrent deletions: junction sequence" chart: only junctions seen in
  at least 6 reads are displayed (below that, they are likely noise and
  cluttered the chart). They are still counted in the classification.

## [1.3.0] — 2026-11-30

### Changed

- Full translation of the program to **English**: UI, logs, server
  messages, CLI help, TSV/Excel result headers, JSON keys and output
  file names (e.g. `.results.xlsx`, `.BAMs_for_IGV.zip`,
  `.microindels_*.tsv`, `.allelic_backgrounds.tsv`). README and presets
  translated too.
- Renamed JSON keys of the results view: `flank5`/`flank3`,
  `junction_insertion`, `from_guide`/`to_guide`, `label`, `expected`,
  `theoretical`, `cuts`, `deletions`, `site`, `cut_1based`, `cut_rel`,
  `alleles`, `n_reads`, `pct_of_evaluable`, `events`, `segments`,
  `haplotypes`, `allelic_backgrounds`, `guides_not_found`, etc.
- Footer version corrected (it still said v1.1.3).

### Added

- **Language button** (ES/EN) in the web interface: English by default,
  persisted in the browser. It only affects the interface; result files
  are always in English.
- Microindel sequence chart: when no recurrent alleles with >= 3 reads
  exist in a sample, an explanatory message is shown instead of silently
  hiding the section (it previously looked like a bug).

## [1.2.0] — 2026-11-28

### Added

- **Several FASTQ files in one run** (web and CLI): all samples are
  analyzed under the same conditions, one sample per file, each named
  after its file. The results page shows per-sample tabs and a
  comparison table; downloads are per sample.
- Expected deletion coordinates are now optional: with two or more
  guides they are derived from the guide cuts according to the
  nuclease.
- Theoretical deletion (size and guide cuts) shown in the junction
  chart, next to the difference (Delta) of each observed variant.
- Result filenames in English (`.results.xlsx`, `.BAMs_for_IGV.zip`).

### Fixed

- Templated-insertion edge trimming is conservative and evidence-based:
  only bases with real evidence of loss are trimmed, so 5'-edge bases
  that are probably real insertions are preserved, and each observed
  insertion form stays in its own group (no similarity-based grouping).

## [1.1.3] — 2026-11-25

### Added

- Version archived in Zenodo (DOI 10.5281/zenodo.24534251).

## [1.1.2] — 2026-11-23

### Fixed

- Installation dependencies: `biopython` was missing (used by
  `refs.py`/`pipeline.py`) and `pysam` was removed since it is not used
  (BAM writing is pure Python). Installing from scratch failed without
  these changes.
- CI: matrix reduced to ubuntu + macos (on Windows `mappy` has no
  precompiled binaries; using WSL or conda is documented).

## [1.1.1] — 2026-11-18

### Changed

- Package name: ampdel -> **nanodelfy** (a free name on PyPI, chosen by
  the author; derived from NanoDel, the original development). The
  package, CLI executable, presets, documentation and tests were renamed.
  No functional changes.

## [1.1.0] — 2026-11-18

### Added

- Statistical noise-calibration layer (non-parametric, CRISPRLungo-like
  but empirical): the null distribution is estimated with the sample's
  own WT reads; every informative read receives empirical p-values
  (`p_as_margin`, `p_max_d`) and a `sig_noise` indicator; the summary
  includes CALIB_NULL / CALIB_SIG / CALIB_EXP_FP (expected false
  positives under H0). The deterministic classification does NOT
  change: the layer is additive and disables itself if there are fewer
  than 20 WT reads (with a warning) or with `--no-calibration`.
- Direct junction search (4th source of evidence) in
  `classify_deletion`: exact 8 nt seeds on both sides of the expected
  junction + flank identity verification. Fixes the weak EDIT fallback
  in small deletions (~120 bp): the flank5+flank3 junction is evidence
  independent of the deletion size.
- Specificity control for the junction search: if the junction already
  exists natively in the WT (flanks inside composite repeats, e.g.
  pseudopalindromic FRT sites), the search is automatically disabled
  for the whole amplicon (found with the real MmC7 control: 8,579 false
  positives without this control; 0 with it).

### Validation

- MmC7 control (9,648 simulated WT reads, badread ont_hac): structural
  classes identical to version 1.0.0 (0 false positives); statistical
  layer: 0 significant edited reads, expected FP 0.
- amp120 (real 120 bp deletion, 293 WT + 298 EDIT): sensitivity
  94.6 % -> 95.0 % (one EDIT read recovered by the junction search),
  0 false positives; the 283 edited reads are statistically significant
  (p < 0.05), expected FP 1.05.
- Tests: 15/15 (8 of junction search and calibration, including the FRT
  repeats case).

### Fixed

- CLI: the `--wt-min`/`--wt-max` options were missing (immediate error
  if used).

## [1.0.0] — 2026-11-18

First public version. nanodelfy unifies and generalizes the NanoDel app
(AESC7 and MmC7 versions) for use with any amplicon.

### Added

- Unification of the two NanoDel versions (AESC7 and MmC7) into a
  single `nanodelfy` package with a `src/` layout and a two-subcommand
  CLI: `nanodelfy run` (reproducible pipeline) and `nanodelfy web`
  (local web interface).
- Generalization: deletion coordinates, amplicon and guides are
  parameters; the EDIT reference is generated from the WT automatically.
- `nuclease` parameter (`cas9`/`cas12a`) in `locate_cut_sites` and in
  the web interface: nuclease-specific cut rules (Cas9: NGG, blunt cut;
  Cas12a: TTTV, nicks at 18/23 nt from the PAM-proximal end).
- JSON presets (`aesc7.json`, `mmc7.json`) with the validated
  parameters of the original amplicons.
- Automated tests: cut sites (Cas9 and Cas12a, both strands) and an
  end-to-end pipeline smoke test with synthetic data (30 WT + 30 EDIT,
  120 nt deletion).
- Full documentation: README, CHANGELOG, LICENSE (MIT), CITATION.cff,
  CONTRIBUTING and a CI workflow (GitHub Actions).
- Optional WT window (`wt_min`/`wt_max`): if not provided, it is
  derived from the amplicon size (±4 %) instead of being fixed to a
  specific amplicon.
- Optional FRT module with explicit activation (`frt_analysis`
  true/false) or automatic (canonical FRT guide).

### Fixed

- R3EB_B patch: reconstruction of deletion junctions from soft-clipped
  tails (included since the repaired NanoDel versions).
- False positive in WT reads with errors concentrated in one segment
  (inherited structural classifier).

### Inherited from NanoDel (previous versions)

- Per-read classifier with dual alignment (WT and EDIT).
- Microindel analysis around guide cuts.
- FRT-specific module (MmC7).
