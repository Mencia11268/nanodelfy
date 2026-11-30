"""nanodelfy command-line interface.

Subcommands:
  nanodelfy run   — runs the full pipeline on one sample (reproducible)
  nanodelfy web   — starts the local web interface (same as the original app)

Parameters are passed via CLI options or a preset JSON (--preset). The
bundled presets (nanodelfy/presets/*.json) are real examples of the AESC7
and MmC7 amplicons used during development.
"""
from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

# Default parameters: neutral and documented in the README.
# The user must ALWAYS provide the coordinates of the expected deletion
# (deletion_start / deletion_end, 1-based inclusive) on their amplicon.
DEFAULT_PARAMS: dict = {
    "deletion_start": None,        # required
    "deletion_end": None,          # required
    "min_quality": 10,
    "min_length": 200,
    "max_length": 5000,
    "breakpoint_tolerance": 50,
    "nhej_search_window": 500,
    "min_junction_insertion": 5,
    "min_sv_deletion": 1500,
    "min_edit_ref_coverage": 0.80,
    "min_mapq": 20,
    "wt_min": None,                # optional: WT read length window
    "wt_max": None,
    "guides": "",
    "nuclease": "cas9",
    "microindel_window": 20,
    "microindel_max_indel": 50,
    "microindel_large_del_threshold": 100,
    "frt_analysis": None,          # None=auto, explicit True/False
    "frt_guide": None,
}


def _load_preset(path: Path) -> dict:
    with open(path) as f:
        preset = json.load(f)
    if not isinstance(preset, dict):
        raise SystemExit(f"Invalid preset: {path} (must be a JSON object)")
    return preset


def _cmd_run(args: argparse.Namespace) -> None:
    from .core.pipeline import run_full_pipeline

    params = dict(DEFAULT_PARAMS)
    if args.preset:
        params.update(_load_preset(Path(args.preset)))
    # CLI options take priority over the preset.
    # Mapping of argparse names → pipeline parameter names.
    aliases = {"del_start": "deletion_start", "del_end": "deletion_end"}
    for key, val in vars(args).items():
        if val is None:
            continue
        key = aliases.get(key, key)
        if key in params:
            params[key] = val

    ds, de = params.get("deletion_start"), params.get("deletion_end")
    if ds is None and de is None:
        if not params.get("guides"):
            raise SystemExit(
                "Expected deletion coordinates missing: use "
                "--del-start/--del-end, a --preset that includes them, or "
                "--guides with two or more guides to derive them "
                "(1-based, inclusive, on the WT amplicon).")
        # both empty with guides: the pipeline derives them
    elif ds is None or de is None:
        raise SystemExit(
            "Provide both coordinates (--del-start and --del-end) or "
            "neither (they are derived from the guides).")

    # Several FASTQs in one call: one sample per file, all with the same
    # conditions. Each sample is named after its file.
    fastqs = [Path(f) for f in args.fastq]
    if args.name and len(fastqs) > 1:
        raise SystemExit(
            "--name can only be used with a single FASTQ; with several "
            "files, each sample is named after its file.")

    def _name(f: Path) -> str:
        if args.name:
            return args.name
        n = f.name
        for suf in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
            if n.lower().endswith(suf):
                n = n[: -len(suf)]
                break
        return n.split(".")[0] or "sample"

    try:
        for f in fastqs:
            if len(fastqs) > 1:
                print(f"\n=== Sample: {f.name} ===")
            res = run_full_pipeline(
                job_dir=Path(args.out) / _name(f),
                fastq_path=f,
                wt_fasta_path=Path(args.wt),
                sample_name=_name(f),
                params=params,
                log=lambda m: print(m),
            )
    except ValueError as e:
        raise SystemExit(f"Error: {e}")
    if len(fastqs) == 1:
        out_dir = Path(args.out) / _name(fastqs[0]) / "results"
        print(f"\nResults in {out_dir}")
        for k in ("read_classification", "summary", "microindels_summary"):
            if k in res.get("files", {}):
                print(f"  · {res['files'][k]}")
    else:
        print(f"\nResults in {Path(args.out)} (one subfolder per sample)")


def _cmd_web(args: argparse.Namespace) -> None:
    import threading
    import time
    import webbrowser

    import uvicorn
    from .server import app

    url = f"http://{args.host}:{args.port}"
    print()
    print("=" * 60)
    print(f"  nanodelfy web · open {url} in your browser")
    print("  Press Ctrl+C to stop the application")
    print("=" * 60)
    print()

    if not args.no_browser:
        def _open():
            time.sleep(1.2)
            try:
                webbrowser.open(url)
            except Exception:
                pass
        threading.Thread(target=_open, daemon=True).start()

    uvicorn.run(app, host=args.host, port=args.port, log_level="warning")


def build_parser() -> argparse.ArgumentParser:
    ap = argparse.ArgumentParser(
        prog="nanodelfy",
        description="nanodelfy — CRISPR deletions in long-read (Nanopore/PacBio) "
                    "amplicons with Cas9 or Cas12a.")
    sub = ap.add_subparsers(dest="command", required=True)

    run = sub.add_parser("run", help="run the pipeline on one or more samples")
    run.add_argument("--fastq", required=True, nargs="+",
                    help="one or more FASTQ files (optionally .gz); one per "
                         "sample, all with the same conditions")
    run.add_argument("--wt", required=True,
                    help="FASTA of the WT amplicon (the EDIT reference is generated automatically)")
    run.add_argument("--out", required=True, help="output directory")
    run.add_argument("--name", default=None, help="sample name")
    run.add_argument("--preset", default=None,
                    help="JSON with parameters (see nanodelfy/presets/)")
    run.add_argument("--del-start", type=int, default=None,
                    help="expected deletion start (1-based, inclusive)")
    run.add_argument("--del-end", type=int, default=None,
                    help="expected deletion end (1-based, inclusive)")
    run.add_argument("--min-quality", type=int, default=None)
    run.add_argument("--min-length", type=int, default=None)
    run.add_argument("--max-length", type=int, default=None)
    run.add_argument("--breakpoint-tolerance", type=int, default=None)
    run.add_argument("--min-sv-deletion", type=int, default=None,
                    help="minimum structural deletion size (nt). Lower it "
                         "(e.g. 100) for small deletions (~120 bp)")
    run.add_argument("--min-mapq", type=int, default=None)
    run.add_argument("--wt-min", type=int, default=None,
                    help="minimum length of 'WT-like' reads "
                         "(default: amplicon −4 %%)" )
    run.add_argument("--wt-max", type=int, default=None,
                    help="maximum length of 'WT-like' reads "
                         "(default: amplicon +4 %%)")
    run.add_argument("--nhej-search-window", type=int, default=None)
    run.add_argument("--guides", default=None,
                    help="guides, one per line: 'label: SEQUENCE' "
                         "(DNA or RNA, 20 nt Cas9 / 23-24 nt Cas12a)")
    run.add_argument("--nuclease", choices=["cas9", "cas12a"], default=None,
                    help="nuclease: cas9 (NGG PAM, blunt cut) or cas12a "
                         "(TTTV PAM, staggered 18/23 nt cut)")
    run.add_argument("--microindel-window", type=int, default=None)
    run.add_argument("--microindel-max-indel", type=int, default=None)
    run.add_argument("--microindel-large-del-threshold", type=int, default=None)
    run.add_argument("--frt-analysis", dest="frt_analysis",
                    action="store_true", default=None,
                    help="force the FRT module (default: auto)")
    run.add_argument("--no-calibration", dest="calibration",
                    action="store_false", default=None,
                    help="disable the statistical noise-calibration layer "
                         "(empirical p-values from WT reads)")
    run.set_defaults(func=_cmd_run)

    web = sub.add_parser("web", help="local web interface")
    web.add_argument("--host", default="127.0.0.1")
    web.add_argument("--port", type=int, default=8765)
    web.add_argument("--no-browser", action="store_true")
    web.set_defaults(func=_cmd_web)

    return ap


def main(argv=None):
    args = build_parser().parse_args(argv)
    args.func(args)


if __name__ == "__main__":
    main()
