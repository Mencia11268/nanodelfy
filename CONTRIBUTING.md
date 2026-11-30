# Contributing to nanodelfy

Thanks for your interest.

## Local development

```bash
git clone https://github.com/Mencia11268/nanodelfy.git
cd nanodelfy
pip install -e . pytest
pytest
```

The tests are self-contained (they generate their own synthetic data) and
take ~2 seconds. Any change to the classifier or the cut sites must include
or update tests.

## What to contribute

- **Presets**: add a JSON file in `src/nanodelfy/presets/` with the
  validated parameters for your amplicon (no personal patient data).
- **Nucleases**: the cutting rules live in `_NUCLEASE_SPECS`
  (`src/nanodelfy/core/microindel.py`); add yours with its literature.
- **Bugs**: open an issue with the version (`nanodelfy --help` does not show
  it; use `python -c "import nanodelfy; print(nanodelfy.__version__)"`),
  the exact command and, if possible, a minimal FASTQ that reproduces the
  failure.

## Ground rules

- Code and comments in English (since v1.3.0 the whole program is in
  English; keep it consistent).
- Keep the CLI and preset compatibility (1.0.0 is public API).
- Do not upload real sequencing data without anonymizing it.
