"""FastAPI server: web routes + JSON API to launch and poll jobs."""
from __future__ import annotations
import os, re, uuid, shutil, traceback, threading, json
from pathlib import Path
from datetime import datetime
from typing import Dict, Any

from fastapi import FastAPI, Request, UploadFile, File, Form, HTTPException
from fastapi.responses import HTMLResponse, JSONResponse, FileResponse
from fastapi.staticfiles import StaticFiles
from fastapi.templating import Jinja2Templates

from .core.pipeline import run_full_pipeline


# --------- storage paths ----------------------------------------------------
BASE_DIR = Path(__file__).resolve().parent
WORK_DIR = Path(os.environ.get("NANODEL_WORK_DIR",
                               Path.cwd() / "uploads")).resolve()
WORK_DIR.mkdir(parents=True, exist_ok=True)

app = FastAPI(title="nanodelfy")
templates = Jinja2Templates(directory=str(BASE_DIR / "templates"))
app.mount("/static", StaticFiles(directory=str(BASE_DIR / "static")), name="static")

# In-memory state of launched jobs (not persistent)
JOBS: Dict[str, Dict[str, Any]] = {}


def _safe_sample_name(name: str) -> str:
    name = re.sub(r"[^A-Za-z0-9_.-]+", "_", name.strip())
    return name or "sample"


# ============================================================
# Web routes
# ============================================================

@app.get("/", response_class=HTMLResponse)
def index(request: Request):
    return templates.TemplateResponse(request, "index.html", {})


@app.get("/job/{job_id}", response_class=HTMLResponse)
def job_page(request: Request, job_id: str):
    if job_id not in JOBS:
        raise HTTPException(404, "Job not found")
    return templates.TemplateResponse(
        request, "job.html",
        {"job_id": job_id, "job": JOBS[job_id]},
    )


# ============================================================
# API
# ============================================================

@app.post("/api/run")
async def api_run(
    fastq: list[UploadFile] = File(...),
    wt_fasta: UploadFile = File(...),
    sample_name: str = Form(""),
    deletion_start: str = Form(""),
    deletion_end: str = Form(""),
    min_quality: int = Form(10),
    min_length: int = Form(800),
    max_length: int = Form(4000),
    breakpoint_tolerance: int = Form(20),
    min_sv_deletion: int = Form(1500),
    min_edit_ref_coverage: float = Form(0.90),
    min_mapq: int = Form(20),
    wt_min: int = Form(2800),
    wt_max: int = Form(3500),
    nhej_search_window: int = Form(500),
    min_junction_insertion: int = Form(5),
    guides: str = Form(""),
    nuclease: str = Form("cas9"),
    guide_max_mismatch: int = Form(1),
    snp_min_alt_freq: float = Form(0.20),
    snp_min_depth: int = Form(10),
    calibration: bool = Form(True),
    microindel_window: int = Form(20),
    microindel_max_indel: int = Form(50),
    microindel_large_del_threshold: int = Form(100),
):
    # Quick validations
    def _coord(value: str, name: str):
        value = (value or "").strip()
        if not value:
            return None
        try:
            n = int(value)
        except ValueError:
            raise HTTPException(400, f"{name} must be an integer.")
        if n < 1:
            raise HTTPException(400, f"{name} must be >= 1 (1-based).")
        return n

    del_start = _coord(deletion_start, "Deletion start")
    del_end = _coord(deletion_end, "Deletion end")
    if (del_start is None) != (del_end is None):
        raise HTTPException(400, "Provide both deletion coordinates or "
                                  "neither (they are derived from the guides).")
    if del_start is not None and del_end <= del_start:
        raise HTTPException(400, "Invalid coordinates: end must be greater "
                                 "than start (1-based).")
    if del_start is None and not (guides or "").strip():
        raise HTTPException(400, "Without deletion coordinates you need at "
                                  "least two guides to derive them "
                                  "automatically.")

    job_id = datetime.now().strftime("%Y%m%d_%H%M%S_") + uuid.uuid4().hex[:6]
    job_dir = WORK_DIR / job_id
    job_dir.mkdir(parents=True, exist_ok=True)

    def _name_from_file(filename: str) -> str:
        """Sample name from the file (without the fastq extension)."""
        name = (filename or "").rsplit("/", 1)[-1].rsplit("\\", 1)[-1]
        for suf in (".fastq.gz", ".fq.gz", ".fastq", ".fq"):
            if name.lower().endswith(suf):
                name = name[: -len(suf)]
                break
        return _safe_sample_name(name)

    # Several FASTQs in one request: one sample per file, all with the
    # same conditions. Each sample is named after its file.
    samples = []          # [(name, fastq_path)]
    seen = {}
    for f in fastq:
        fastq_name = f.filename or "input.fastq.gz"
        if not fastq_name.endswith((".fastq", ".fastq.gz", ".fq", ".fq.gz")):
            raise HTTPException(400, "The reads file must be a FASTQ "
                                      "(.fastq/.fastq.gz/.fq/.fq.gz).")
        name = _name_from_file(fastq_name)
        seen[name] = seen.get(name, 0) + 1
        if seen[name] > 1:
            name = f"{name}_{seen[name]}"
        fastq_path = job_dir / f"input_{len(samples)}_{name}.fastq"
        with open(fastq_path, "wb") as out:
            shutil.copyfileobj(f.file, out)
        samples.append((name, fastq_path))
    if not samples:
        raise HTTPException(400, "Upload at least one FASTQ file.")

    wt_path = job_dir / "amplicon_WT_input.fa"
    with open(wt_path, "wb") as f:
        shutil.copyfileobj(wt_fasta.file, f)

    # Analysis label (header): the one typed in the form, or the single
    # sample's name / "multiple_samples" if left empty
    label = _safe_sample_name(sample_name) if (sample_name or "").strip() else (
        samples[0][0] if len(samples) == 1 else "multiple_samples")
    sample_name = label

    params = {
        "deletion_start": del_start,
        "deletion_end": del_end,
        "min_quality": min_quality,
        "min_length": min_length,
        "max_length": max_length,
        "breakpoint_tolerance": breakpoint_tolerance,
        "min_sv_deletion": min_sv_deletion,
        "min_edit_ref_coverage": min_edit_ref_coverage,
        "min_mapq": min_mapq,
        "wt_min": wt_min,
        "wt_max": wt_max,
        "nhej_search_window": nhej_search_window,
        "min_junction_insertion": min_junction_insertion,
        "guides": guides,
        "nuclease": nuclease,
        "guide_max_mismatch": guide_max_mismatch,
        "snp_min_alt_freq": snp_min_alt_freq,
        "snp_min_depth": snp_min_depth,
        "calibration": calibration,
        "microindel_window": microindel_window,
        "microindel_max_indel": microindel_max_indel,
        "microindel_large_del_threshold": microindel_large_del_threshold,
    }

    job = {
        "id": job_id,
        "sample_name": sample_name,
        "status": "running",
        "progress": 0,
        "stage": "Starting",
        "log": [],
        "result": None,
        "error": None,
        "params": params,
        "job_dir": str(job_dir),
        "created_at": datetime.now().isoformat(timespec="seconds"),
    }
    JOBS[job_id] = job

    def _log(msg: str):
        job["log"].append(f"[{datetime.now().strftime('%H:%M:%S')}] {msg}")

    def _set_progress(p: int, s: str):
        job["progress"] = p
        job["stage"] = s

    def _worker():
        n = len(samples)
        try:
            results = []
            for i, (name, fastq_path) in enumerate(samples):
                def _log_m(msg, _n=name):
                    _log(f"[{_n}] {msg}")

                def _set_progress_m(p, s, _i=i, _n=name, _n_total=n):
                    # global progress: fraction of finished samples plus
                    # the fraction of the current sample
                    job["progress"] = int(100 * (_i + p / 100) / _n_total)
                    job["stage"] = f"Sample {_i + 1}/{_n_total} · {_n}: {s}"

                _log(f"=== Sample {i + 1}/{n}: {name} ===")
                sub = run_full_pipeline(
                    job_dir=job_dir / "samples" / f"{i:02d}_{name}",
                    fastq_path=fastq_path,
                    wt_fasta_path=wt_path,
                    sample_name=name,
                    params=params,
                    log=_log_m,
                    set_progress=_set_progress_m,
                )
                results.append({"name": name, "result": sub})
            job["result"] = {"samples": results}
            job["status"] = "done"
            job["progress"] = 100
            job["stage"] = "Completed"
        except Exception as e:
            job["status"] = "error"
            job["error"] = f"{type(e).__name__}: {e}"
            job["log"].append("ERROR: " + job["error"])
            job["log"].append(traceback.format_exc())

    threading.Thread(target=_worker, daemon=True).start()
    return {"job_id": job_id}


@app.get("/api/job/{job_id}")
def api_job(job_id: str):
    if job_id not in JOBS:
        raise HTTPException(404, "Job not found")
    return JOBS[job_id]


@app.get("/api/download/{job_id}/{kind}")
def api_download(job_id: str, kind: str):
    job = JOBS.get(job_id)
    if not job:
        raise HTTPException(404, "Job not found")
    if job["status"] != "done":
        raise HTTPException(400, "The job has not finished yet")

    if kind == "all":
        """Zip with all the job results (a single download)."""
        import zipfile
        job_dir = Path(job["job_dir"])
        zip_path = job_dir / f"{job['sample_name']}_results.zip"
        if not zip_path.exists():
            # new format: one subfolder per sample under samples/;
            # old format: everything in results/
            samples_dir = job_dir / "samples"
            with zipfile.ZipFile(zip_path, "w", zipfile.ZIP_DEFLATED) as zf:
                root = samples_dir if samples_dir.is_dir() else job_dir / "results"
                for p in sorted(root.rglob("*")):
                    if p.is_file():
                        zf.write(p, p.relative_to(root.parent))
        return FileResponse(zip_path, filename=zip_path.name,
                            media_type="application/zip")

    # new multi-sample format: kind = "s<index>_<type>"
    result = job["result"] or {}
    m = re.match(r"^s(\d+)_(.+)$", kind)
    if m and isinstance(result.get("samples"), list):
        idx, sub_kind = int(m.group(1)), m.group(2)
        try:
            files = result["samples"][idx]["result"]["files"]
        except (IndexError, KeyError, TypeError):
            raise HTTPException(404, f"Unknown sample in the job: {kind}")
    elif isinstance(result.get("samples"), list):
        # new format without index: not valid
        raise HTTPException(404, f"Unknown file type: {kind} "
                                 "(specify the sample: s0_, s1_, ...)")
    else:
        files = result.get("files", {})
        sub_kind = kind
    if sub_kind not in files:
        raise HTTPException(404, f"Unknown file type: {kind}")
    path = Path(files[sub_kind])
    if not path.exists():
        raise HTTPException(404, "File not found on disk")
    media = "application/octet-stream"
    if path.suffix == ".tsv":
        media = "text/tab-separated-values"
    elif path.suffix == ".xlsx":
        media = "application/vnd.openxmlformats-officedocument.spreadsheetml.sheet"
    elif path.suffix == ".zip":
        media = "application/zip"
    return FileResponse(path, filename=path.name, media_type=media)
