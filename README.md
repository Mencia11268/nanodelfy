# nanodelfy

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.24498244.svg)](https://doi.org/10.5281/zenodo.24498244)

**nanodelfy** (from *NanoDel*, its original development) classifies long reads
(Nanopore/PacBio) of CRISPR amplicons with large deletions between two cut
points, with support for **Cas9 and Cas12a**, amplicons of any size and
deletions from ~120 bp up to several kb.

nanodelfy was born from the unification of the two versions of the NanoDel app
developed for the AESC7 and MmC7 amplicons (FRT-FRT deletions), now
generalized so that any laboratory can analyze its own amplicons.

- Two references: you only need the **WT** amplicon FASTA; nanodelfy
  generates the EDIT reference (amplicon with the expected deletion)
  automatically.
- Per-read classification: WT, exact deletion, extended deletion, deletion
  with insertion, inversion, truncated reads (non-informative)...
- Microindels around guide cuts, with nuclease-specific rules for
  Cas9 (NGG PAM, blunt cut) and Cas12a (TTTV PAM, staggered cut).
- Two interfaces: **local web** (drag and drop your FASTQ) and a
  reproducible **CLI** (`nanodelfy run`), with JSON presets.
- Interface language: English by default, with an ES/EN toggle button in the
  web interface (the choice is remembered in your browser).

## Hosted web version (no installation)

You can use the nanodelfy web interface without installing anything, by
deploying it for free on your own Render account (no credit card required;
the service sleeps after 15 minutes of inactivity and wakes up on its own
when visited):

[![Deploy to Render](https://render.com/images/deploy-to-render-button.svg)](https://render.com/deploy?repo=https://github.com/Mencia11268/nanodelfy)

Click the button, create a free account (or sign in), confirm the free plan
and wait a few minutes for the build. You will get a public URL like
`https://nanodelfy-xxxx.onrender.com` ready to share with other users.
Upload samples as `.fastq.gz` (compressed) to minimize upload time.

## Installation

Requirements: Python 3.10 or higher.

```bash
pip install nanodelfy          # from PyPI (when published)
```

From source (this repository):

```bash
git clone https://github.com/Mencia11268/nanodelfy.git
cd nanodelfy
pip install .
```

Dependencies: `mappy` (the minimap2 aligner for Python), `biopython`,
`pandas`, `openpyxl`, `fastapi`, `uvicorn`. BAM writing is pure Python (no
samtools or pysam needed).

On **Windows**, `mappy` has no precompiled binaries: use the WSL subsystem
(or conda) to install nanodelfy.

## Quick start

### Web interface

```bash
nanodelfy web            # opens http://127.0.0.1:8765
```

Upload your FASTQ and the WT amplicon FASTA, enter the expected deletion
coordinates (or let the guides derive them) and press Analyze. You can select
several FASTQ files in one request: they are all analyzed under the same
conditions, each sample is named after its file, and the results page includes
per-sample tabs and a comparison table.

### Command line

```bash
nanodelfy run \
  --fastq sample.fastq.gz \
  --wt amplicon_WT.fa \
  --out output \
  --del-start 1438 --del-end 1557 \
  --min-sv-deletion 100 \
  --guides "guide1: CCGAAGTTCCTATTCTCTAG" \
  --nuclease cas9
```

With several FASTQ files (one sample per file, same conditions):

```bash
nanodelfy run --fastq sample_A.fastq sample_B.fastq sample_C.fastq \
  --wt amplicon_WT.fa --out output --del-start 1438 --del-end 1557
```

Or with a preset:

```bash
nanodelfy run --fastq sample.fastq --wt amplicon_WT.fa --out output \
  --preset $(python -c "import nanodelfy, pathlib; print(pathlib.Path(nanodelfy.__file__).parent / 'presets' / 'mmc7.json')")
```

## Parameters

The same parameters work on the web (form fields) and in the CLI.

| Parameter | Default | Description |
|---|---|---|
| `deletion_start`, `deletion_end` | required* | 1-based inclusive coordinates of the expected deletion on the WT amplicon. *Can be omitted if two or more guides are provided: the expected deletion is derived from the guide cuts according to the nuclease. |
| `min_quality` | 10 | Minimum mean quality per read (Phred). Lower it to 7 for noisy data. |
| `min_length`, `max_length` | 200 / 5000 | Minimum/maximum read length after filtering. Adjust to the expected range of your amplicon (e.g. 800-5000 for ~3.9 kb amplicons). |
| `breakpoint_tolerance` | 50 | Tolerance (nt) to consider a deletion junction "exact". |
| `min_sv_deletion` | 1500 | Minimum size (nt) of the detectable structural deletion. **Lower it below your deletion size**: 100 for ~120 bp deletions. |
| `min_mapq` | 20 | Minimum MAPQ of the primary alignment. |
| `min_edit_ref_coverage` | 0.80 | Minimum coverage of the EDIT reference to accept a read as edited. |
| `wt_min`, `wt_max` | auto (±4 %) | Length window of "WT-like" reads. If omitted, it is derived from the amplicon size. |
| `nhej_search_window` | 500 | Search window for NHEJ junctions around each breakpoint. |
| `guides` | empty | Guides, one per line in `label: SEQUENCE` format (DNA or RNA, U/T). With two or more guides the theoretical deletion size is also calculated (distance between cuts, according to the nuclease), shown in the junction chart next to the difference (Δ) of each observed variant. |
| `nuclease` | cas9 | `cas9` (20 nt protospacer, NGG PAM, blunt cut 3 nt upstream of the PAM) or `cas12a` (23-24 nt protospacer, TTTV PAM, nicks at 18 and 23 nt from the PAM-proximal end). |
| `microindel_window` | 20 | Window (nt) around the cut for the microindel analysis. |
| `microindel_max_indel` | 50 | Maximum indel (nt) considered a microindel. |
| `microindel_large_del_threshold` | 100 | Threshold (nt) between microdeletion and large deletion in the microindel tables. |
| `frt_analysis` | auto | Optional FRT module (conservative analysis of the FRT region, MmC7 heritage). Auto = activated if one guide is the canonical FRT. |

### Recommended values by deletion size

| Deletion size | `min_sv_deletion` | `breakpoint_tolerance` | Notes |
|---|---|---|---|
| Large (>1 kb, e.g. FRT-FRT) | 1500 | 50 | Default values; AESC7/MmC7 presets. |
| Medium (0.3-1 kb) | ~200 | 30 | Raise `min_mapq` if there are false positives. |
| Small (~120 bp) | 100 | 20 | Widen `nhej_search_window` to 200. |

## Outputs

In `output/results/`:

- `<sample>.read_classification.tsv` — class per read: `read_id`, `length`,
  `class`, WT/EDIT alignments, scores, rule applied, offsets relative to the
  breakpoints, insertions; since v1.1.0, calibration columns
  (`max_d_wt`, `as_margin`, `p_as_margin`, `p_max_d`, `sig_noise`).
- `<sample>.summary.tsv` — counts and percentages per class (including the
  denominator of informative reads).
- `<sample>.results.xlsx` — all of the above in Excel.
- `<sample>.WT.bam`, `<sample>.EDIT.bam` (+ indexes) — alignments per
  reference, ready for IGV.
- `<sample>.microindels_*.tsv` — microindels per read, summary per guide
  and alleles around the cuts.
- `<sample>.BAMs_for_IGV.zip` — BAMs + FASTAs to open in IGV.

### Read classes

| Class | Meaning |
|---|---|
| `WT` / `WT_PARTIAL` | Unedited read (the partial one spans a breakpoint without a deletion; informative). |
| `DEL_EXACT` | Deletion with junction within the tolerance of the expected breakpoints. |
| `DEL_EXTENDED` | Deletion with junction extended beyond the breakpoints (within `nhej_search_window`). |
| `DEL_WITH_INSERTION` | Deletion with insertion >= `min_junction_insertion` nt at the junction (NHEJ). |
| `DEL_TRUNCATED` | Deletion in a truncated read. |
| `INV` | Inversion of the fragment between the breakpoints. |
| `WT_TRUNCATED`, `EDIT_TRUNCATED`, `AMBIGUOUS_TRUNCATED` | Non-informative truncated reads (outside the denominator). |
| `OTHER` | Imprecise indels / non-informative. |

## Nucleases: Cas9 and Cas12a

`locate_cut_sites(..., nuclease=...)` computes the cut sites according to the
nuclease:

- **Cas9**: 20 nt protospacer; blunt cut 3 nt upstream of the PAM (NGG).
  The PAM parameter is informative (it does not block the analysis if
  missing).
- **Cas12a** (Cpf1): 23-24 nt protospacer; TTTV PAM upstream (5');
  staggered cut with nicks at 18 and 23 nt from the PAM-proximal end
  (Zetsche et al. 2015). The aliases `cpf1`, `ascas12a`, `lbcas12a` are
  accepted.

The guide search is exact on both strands of the WT amplicon; distances to
the PAM are computed from the PAM-proximal end of the protospacer, so it
works with 23 or 24 nt guides.

## Bundled presets

In `src/nanodelfy/presets/`:

- `aesc7.json` — AESC7 amplicon (3117 nt), FRT-FRT deletion 1157-2981.
- `mmc7.json` — MmC7 amplicon (3887 nt), FRT-FRT deletion 1438-3295
  (activates the FRT module).

Create your own by copying the structure (plain JSON with the parameters
from the table above) and pass them with `--preset my_preset.json`.

## Statistical layer (noise calibration)

Since v1.1.0 nanodelfy separates signal from noise **without altering the
deterministic classification**. The method is an empirical calibration:

1. Null hypothesis H0: "the read is WT (sequencing noise only)".
2. The null distribution is estimated with the sample's **own WT reads**
   (WT and WT_PARTIAL classes): they share the same sequencing noise.
   If there are fewer than 20 WT reads, the layer is skipped with a warning
   (or disable it with `--no-calibration`).
3. Statistics per read: `max_d_wt` (the largest CIGAR deletion against WT)
   and `as_margin` (EDIT AS − WT AS).
4. Every informative read receives one-sided empirical p-values
   (`p_as_margin`, `p_max_d`) and the `sig_noise` indicator (p < 0.05).

In the summary, the rows `CALIB_NULL` (WT reads used as the null),
`CALIB_SIG` (edited reads with p < 0.05) and `CALIB_EXP_FP` (expected false
positives under H0: the sum of p-values of the edited reads — how many of
them would be compatible with pure WT noise).

Truncated reads in regions identical between WT/EDIT have margin ~0 by
construction: their columns stay empty and do not count as significant.

Validation: in a pure WT sample (9,648 simulated reads), 0 significant reads
and expected FP 0.0; in the amp120 mix (a real 120 bp deletion), the 283
edited reads are significant with 1.05 expected FP.

## Direct junction search (small deletions)

In small deletions (<150 bp) the WT and EDIT references are nearly identical
and the score margin barely exceeds the noise. Since v1.1.0 there is a 4th
source of evidence: the **junction** (5' flank + 3' flank joined) is searched
directly in the read sequence with exact 8 nt seeds and flank identity
verification. The junction only exists in edited reads, whatever the deletion
size.

Specificity control: if the junction already exists natively in the WT
amplicon (flanks inside composite repeats, such as the pseudopalindromic FRT
sites), the signal is not evidence and the search is automatically disabled
for the whole amplicon.

## Limitations

- The statistical calibration is empirical (non-parametric): it needs >= 20
  WT reads in the sample; if editing is nearly complete (zero WT), use a WT
  control sample or disable the layer.
- The EDIT reference is generated as a simple deletion: for alleles with
  known large insertions, those reads will fall into
  `DEL_WITH_INSERTION`/`OTHER`.
- One amplicon per run (by design: one guide pair and one expected
  deletion).

## Development

```bash
pip install -e . pytest
pytest                    # tests: cut sites (Cas9/Cas12a) + end-to-end pipeline
```

The tests use self-generated synthetic data (no downloads required).

## Citation

If you use nanodelfy, cite the version archived in Zenodo:

> Mencia, A., Murillas, R., & Garcia Diez, M. (2026). nanodelfy 1.1.3.
> Zenodo. https://doi.org/10.5281/zenodo.24534251

To refer to the set of versions, use the concept DOI:
https://doi.org/10.5281/zenodo.24498243. The `CITATION.cff` file contains
the citation metadata.

## License

MIT — see [LICENSE](LICENSE).

## History

nanodelfy unifies and generalizes the NanoDel app (AESC7 and MmC7 versions).
Previous development is documented in [CHANGELOG.md](CHANGELOG.md).
