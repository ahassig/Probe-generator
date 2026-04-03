from __future__ import annotations

import io
import logging
import os
import shutil
import subprocess
import sys
import contextlib
from pathlib import Path
import random
from uuid import uuid4

from fastapi import FastAPI, Form, Request, UploadFile, File, BackgroundTasks
from fastapi.responses import HTMLResponse, FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from fastapi.templating import Jinja2Templates
from pydantic import BaseModel

from Bio import Entrez
from Bio import SeqIO
import pandas as pd


APP_ROOT = Path(__file__).resolve().parent
PROJECT_ROOT = APP_ROOT.parent.parent
HCR_ROOT = PROJECT_ROOT / "HCRProbeMakerCL-main" / "v2_0"
HCR_SCRIPT = HCR_ROOT / "HCR.py"

# Input/Output directories (relative to app)
INPUTS_DIR = APP_ROOT / "inputs"
TRANSCRIPTOMES_DIR = INPUTS_DIR / "transcriptomes"
FASTA_INPUTS_DIR = INPUTS_DIR / "fasta"
# Default output directory - can be overridden by custom_output_dir parameter
OUTPUTS_DIR = Path("/Users/andreahassig/Desktop/lyons_lab/probes")

# Ensure directories exist
for d in [INPUTS_DIR, TRANSCRIPTOMES_DIR, FASTA_INPUTS_DIR, OUTPUTS_DIR]:
    d.mkdir(parents=True, exist_ok=True)

# Configure logging for HCR probe generation
logger = logging.getLogger("hcr_probe_generator")
logger.setLevel(logging.DEBUG)

# File handler - logs to the app directory
log_file = APP_ROOT / "hcr_app.log"
file_handler = logging.FileHandler(log_file)
file_handler.setLevel(logging.DEBUG)
file_formatter = logging.Formatter('%(asctime)s - %(name)s - %(levelname)s - %(message)s')
file_handler.setFormatter(file_formatter)
logger.addHandler(file_handler)

# Console handler for immediate feedback
console_handler = logging.StreamHandler()
console_handler.setLevel(logging.INFO)
console_formatter = logging.Formatter('HCR - %(levelname)s - %(message)s')
console_handler.setFormatter(console_formatter)
logger.addHandler(console_handler)

logger.info("HCR Probe Generator initialized. HCR_ROOT: %s", HCR_ROOT)
logger.info("Inputs dir: %s", INPUTS_DIR)
logger.info("Outputs dir: %s", OUTPUTS_DIR)

if str(HCR_ROOT) not in sys.path:
    sys.path.append(str(HCR_ROOT))

from mainscript_core import cleanup, variables, idpotentialprobes  # noqa: E402

app = FastAPI()
app.mount("/static", StaticFiles(directory=APP_ROOT / "static"), name="static")
templates = Jinja2Templates(directory=APP_ROOT / "templates")

JOBS: dict[str, dict[str, str]] = {}
BATCHES: dict[str, dict] = {}
BATCH_PROGRESS: dict[str, dict] = {}


class UserInputError(Exception):
    pass


class ProbeCountRequest(BaseModel):
    target_id: str | None = None
    raw_sequence: str | None = None
    sequence_type: str
    homopolymer_max: int
    ncbi_email: str | None = None
    ncbi_api_key: str | None = None


def _normalize_output_dir(project_name: str, custom_dir: str | None = None) -> Path:
    """Resolve output directory.
    
    If custom_dir is provided and valid, use it as the base directory.
    Otherwise, use the default OUTPUTS_DIR / project_name.
    """
    if not project_name.strip():
        raise UserInputError("Project name is required.")
    safe_name = Path(project_name).name
    
    if custom_dir and custom_dir.strip():
        # Use custom directory
        custom_path = Path(custom_dir).expanduser().resolve()
        # Create the directory if it doesn't exist
        try:
            custom_path.mkdir(parents=True, exist_ok=True)
        except Exception as exc:
            raise UserInputError(f"Cannot create custom output directory: {exc}")
        return custom_path / safe_name
    else:
        # Use default directory
        return OUTPUTS_DIR / safe_name


def _register_transcriptome(filepath: str) -> Path:
    """Copy or symlink a transcriptome file to the local inputs directory.
    Returns the local path to the transcriptome.
    """
    src = Path(filepath).expanduser().resolve()
    if not src.exists():
        raise UserInputError(f"Transcriptome file not found: {src}")
    if not src.is_file():
        raise UserInputError(f"Transcriptome path is not a file: {src}")
    
    # Use the filename as the local name
    local_name = src.name
    local_path = TRANSCRIPTOMES_DIR / local_name
    
    # If file already exists with same name and size, skip copy
    if local_path.exists() and local_path.stat().st_size == src.stat().st_size:
        logger.info("Transcriptome already registered: %s -> %s", src, local_path)
        return local_path
    
    # Copy the file
    logger.info("Copying transcriptome: %s -> %s", src, local_path)
    shutil.copy2(src, local_path)
    return local_path


def _list_transcriptomes() -> list[dict[str, str]]:
    """List all registered transcriptome files."""
    files = []
    if TRANSCRIPTOMES_DIR.exists():
        for f in sorted(TRANSCRIPTOMES_DIR.glob("*.fasta")):
            files.append({"name": f.name, "path": str(f), "size_mb": f.stat().st_size / (1024 * 1024)})
        for f in sorted(TRANSCRIPTOMES_DIR.glob("*.fa")):
            if f.name not in [x["name"] for x in files]:
                files.append({"name": f.name, "path": str(f), "size_mb": f.stat().st_size / (1024 * 1024)})
    return files


def _resolve_blast_ref(blast_ref: str | None) -> str | None:
    """Resolve a BLAST reference filename to an absolute path.
    
    If blast_ref is just a filename (no path separators), resolve it to
    the transcriptomes directory. If it's already an absolute path, use it as-is.
    Returns None if blast_ref is empty/None.
    """
    if not blast_ref or not blast_ref.strip():
        return None
    
    blast_ref = blast_ref.strip()
    
    # If it's just a filename (no path separators), resolve to transcriptomes dir
    if "/" not in blast_ref and "\\" not in blast_ref:
        blast_path = TRANSCRIPTOMES_DIR / blast_ref
        if not blast_path.exists():
            raise UserInputError(
                f"BLAST transcriptome '{blast_ref}' not found in {TRANSCRIPTOMES_DIR}. "
                f"Place the FASTA file in that directory and try again."
            )
        return str(blast_path)
    
    # If it's an absolute or relative path, validate it exists
    blast_path = Path(blast_ref).expanduser().resolve()
    if not blast_path.exists():
        raise UserInputError(f"BLAST reference file not found: {blast_path}")
    if not blast_path.is_file():
        raise UserInputError(f"BLAST reference is not a file: {blast_path}")
    return str(blast_path)


def _parse_targets_from_dataframe(df) -> list[dict[str, str]]:
    if df is None or df.empty:
        raise UserInputError("No rows found in the input file.")
    if df.shape[1] < 2:
        raise UserInputError("Input file must have at least two columns.")
    rows = []
    
    for idx, row in df.iterrows():
        accession = str(row.iloc[0]).strip()
        name = str(row.iloc[1]).strip()
        
        # Look for a sequence in the 3rd column
        raw_sequence = str(row.iloc[2]).strip() if df.shape[1] > 2 else ""

        if accession.lower() == "nan": accession = ""
        if name.lower() == "nan": name = ""
        if raw_sequence.lower() == "nan": raw_sequence = ""

        if not accession and not raw_sequence:
            continue

        # Use Name instead of Custom_1 to keep the UI clean
        if not accession:
            accession = name.replace(" ", "_") if name else f"Target_{idx + 1}"

        if not name:
            name = accession

        rows.append({
            "accession": accession, 
            "name": name, 
            "raw_sequence": raw_sequence
        })
        
    if not rows:
        raise UserInputError("No valid target rows found.")
    return rows


def _write_targets_csv(targets: list[dict[str, str]], dest: Path) -> None:
    df = pd.DataFrame(targets)
    df.to_csv(dest, index=False)


def _setup_entrez(email: str | None, api_key: str | None, require_email: bool = True) -> None:
    env_email = os.environ.get("NCBI_EMAIL", "").strip()
    Entrez.email = (email or env_email).strip()
    if not Entrez.email:
        if require_email:
            raise UserInputError("NCBI email is required (set NCBI_EMAIL or provide it in the form).")
        Entrez.email = "anonymous@example.com"
    env_key = os.environ.get("NCBI_API_KEY", "").strip()
    Entrez.api_key = (api_key or env_key).strip() or None


def _resolve_nuccore_id(identifier: str) -> str:
    if identifier.isdigit():
        handle = Entrez.elink(dbfrom="gene", db="nuccore", id=identifier)
        record = Entrez.read(handle)
        handle.close()
        links = record[0].get("LinkSetDb", [])
        if not links:
            raise UserInputError("No nuccore records linked to this Entrez Gene ID.")
        ids = links[0].get("Link", [])
        if not ids:
            raise UserInputError("No nuccore records linked to this Entrez Gene ID.")
        return ids[0]["Id"]
    return identifier


def _fetch_fasta(identifier: str, seq_kind: str) -> str:
    import time
    try:
        from urllib.error import HTTPError
    except Exception:
        HTTPError = Exception

    nuccore_id = _resolve_nuccore_id(identifier)
    rettype = "fasta_cds_na" if seq_kind == "cds" else "fasta"

    retries = 3
    for attempt in range(retries):
        try:
            handle = Entrez.efetch(db="nuccore", id=nuccore_id, rettype=rettype, retmode="text")
            data = handle.read()
            handle.close()
            if not data.strip():
                raise UserInputError("NCBI returned empty sequence data for this ID.")
            return data
        except HTTPError as exc:
            if getattr(exc, "code", None) == 429 and attempt < retries - 1:
                time.sleep(1 + attempt)
                continue
            raise


def _extract_sequences(fasta_text: str) -> list[str]:
    handle = io.StringIO(fasta_text)
    records = list(SeqIO.parse(handle, "fasta"))
    if not records:
        raise UserInputError("NCBI returned no FASTA records for this ID.")
    return [str(record.seq) for record in records if str(record.seq).strip()]


def _compute_probe_count(seq: str, homopolymer_max: int) -> int:
    if not seq or len(seq) < 52:
        return 0
    clean_seq = cleanup(seq)
    with contextlib.redirect_stdout(io.StringIO()):
        fullseq, cdna, _, hpA, hpT, hpC, hpG, position, table = variables(
            clean_seq,
            "B1",
            homopolymer_max,
            homopolymer_max,
            0,
        )
    result = idpotentialprobes(position, fullseq, cdna, table, hpA, hpT, hpC, hpG, 1.0, 0.0)
    try:
        if isinstance(result, (list, tuple)) and len(result) == 2 and result[0] == 0 and result[1] == 0:
            return 0
    except Exception:
        pass
    newlist = result[0]
    try:
        return int(len(newlist))
    except Exception:
        return 0


def _run_hcr(
    amp: str,
    fasta_path: Path,
    output_dir: Path,
    homopolymer_max: int,
    desired_pairs: int | None,
    gc_range: str | None,
    poly_at_max: int | None,
    poly_gc_max: int | None,
    five_prime_delay: int | None,
    blast_ref: str | None,
    soft_min_pairs: int | None,
) -> subprocess.CompletedProcess:
    logger.info("=== Starting HCR probe generation ===")
    logger.info("Amplifier: %s", amp)
    logger.info("FASTA path: %s", fasta_path)
    logger.info("Output dir: %s", output_dir)
    logger.info("Homopolymer max: %s", homopolymer_max)
    logger.info("BLAST reference: %s", blast_ref if blast_ref else "(not set)")

    # Validate FASTA file exists
    if not fasta_path.exists():
        logger.error("FASTA file does not exist: %s", fasta_path)
        raise UserInputError(f"FASTA file not found: {fasta_path}")

    # Resolve BLAST reference filename to absolute path
    blast_ref_validated = _resolve_blast_ref(blast_ref)
    if blast_ref_validated:
        logger.info("BLAST reference resolved to: %s", blast_ref_validated)

    poly_at_value = poly_at_max if poly_at_max is not None else homopolymer_max
    poly_gc_value = poly_gc_max if poly_gc_max is not None else homopolymer_max
    cmd = [
        os.fspath(Path(os.sys.executable)),
        os.fspath(HCR_SCRIPT),
        "-amp",
        amp,
        "-in",
        os.fspath(fasta_path),
        "-o",
        os.fspath(output_dir),
        "-polyAT",
        str(poly_at_value),
        "-polyCG",
        str(poly_gc_value),
    ]
    if gc_range:
        cmd.extend(["-gc", gc_range])
    if five_prime_delay is not None:
        cmd.extend(["-pause", str(five_prime_delay)])
    if blast_ref_validated:
        cmd.extend(["-blast", blast_ref_validated])
    if soft_min_pairs is not None:
        cmd.extend(["-min", str(soft_min_pairs)])
    if desired_pairs is not None:
        cmd.extend(["-max", str(desired_pairs)])

    logger.info("HCR command: %s", " ".join(cmd))
    logger.info("Working directory: %s", HCR_ROOT)

    # Ensure the subprocess inherits PATH so BLAST is accessible
    env = os.environ.copy()
    # Add miniconda bin directory to PATH if not already present
    conda_bin = "/opt/miniconda3/bin"
    current_path = env.get("PATH", "")
    if conda_bin not in current_path:
        env["PATH"] = f"{conda_bin}:{current_path}"
    logger.info("Subprocess PATH includes conda: %s", conda_bin in env.get("PATH", ""))

    result = subprocess.run(
        cmd,
        cwd=HCR_ROOT,
        capture_output=True,
        text=True,
        check=False,
        env=env,
    )

    logger.info("HCR return code: %s", result.returncode)
    if result.stdout:
        logger.info("HCR stdout (first 500 chars): %s", result.stdout[:500])
    if result.stderr:
        logger.info("HCR stderr (first 500 chars): %s", result.stderr[:500])

    # Check output directory for expected files
    if output_dir.exists():
        fasta_files = list(output_dir.glob("*.fasta"))
        txt_files = list(output_dir.glob("*.txt"))
        logger.info("Output directory contains %s FASTA files and %s TXT files", len(fasta_files), len(txt_files))
        opool_dir = output_dir / "ProbemakerOut" / "OPOOL"
        if opool_dir.exists():
            opool_files = list(opool_dir.glob("*"))
            logger.info("OPOOL directory contains %s files", len(opool_files))
        else:
            logger.warning("OPOOL directory does not exist: %s", opool_dir)
    else:
        logger.error("Output directory does not exist: %s", output_dir)

    return result


def _resolve_batch_targets(batch: dict) -> list[dict]:
    targets = batch["targets"]
    options = batch.get("options", {})
    batch_opts = options.get("batch", {})
    per_target = options.get("per_target", [])
    resolved = []
    for idx, target in enumerate(targets):
        row_opts = per_target[idx] if idx < len(per_target) else {}
        def pick(key):
            if batch_opts.get("apply_to_all"):
                return batch_opts.get(key)
            return row_opts.get(key) or batch_opts.get(key)

        resolved.append(
            {
                "id": f"t{idx}",
                "accession": target["accession"],
                "name": target["name"],
                "raw_sequence": target.get("raw_sequence", ""),
                "sequence_type": pick("sequence_type"),
                "homopolymer_max": pick("homopolymer_max"),
                "amplifier": pick("amplifier"),
                "desired_pairs": pick("desired_pairs"),
                "gc_range": pick("gc_range"),
                "poly_at_max": pick("poly_at_max"),
                "poly_gc_max": pick("poly_gc_max"),
                "five_prime_delay": pick("five_prime_delay"),
                "soft_min_pairs": pick("soft_min_pairs"),
                "blast_ref": pick("blast_ref"),
            }
        )
    return resolved


def _parse_optional_int(value: str | None) -> int | None:
    if value is None:
        return None
    value = str(value).strip()
    if not value:
        return None
    try:
        return int(value)
    except Exception:
        return None


def _find_opool_file(target_dir: Path) -> Path | None:
    opool_dir = target_dir / "ProbemakerOut" / "OPOOL"
    if not opool_dir.exists():
        return None
    files = sorted(opool_dir.glob("*oPool.xlsx"))
    return files[0] if files else None


def _generate_pool_output(batch: dict, pools: dict, progress: dict | None = None, individual: bool = False) -> list[dict]:
    logger.info("=== Starting batch pool generation ===")
    logger.info("Batch output dir: %s", batch.get("output_dir"))
    logger.info("Number of pools: %s", len(pools))

    _setup_entrez(None, None, require_email=False)
    output_dir = Path(batch["output_dir"])
    targets = {t["id"]: t for t in _resolve_batch_targets(batch)}

    logger.info("Resolved %s targets", len(targets))
    for tid, t in targets.items():
        logger.info("  Target %s: accession=%s, name=%s, blast_ref=%s",
                     tid, t.get("accession"), t.get("name"), t.get("blast_ref"))

    if individual:
        pools = {tid: [tid] for tid in targets.keys()}

    total_targets = sum(len(ids) for ids in pools.values())
    if progress is not None:
        progress["total"] = total_targets
        progress["done"] = 0
        progress["status"] = "running"

    results = []
    master_rows = []

    for pool_id, target_ids in pools.items():
        if not target_ids:
            continue

        if individual or len(target_ids) == 1:
            t = targets.get(target_ids[0])
            pool_name = t['name'].strip().replace(" ", "_") if t else f"Target_{target_ids[0]}"
            if not pool_name or pool_name.startswith("Custom_"):
                pool_name = t['accession'] if t else pool_name
        else:
            rand_id = f"{random.randint(0, 99999999):08d}"
            pool_name = f"HL_POOL_{rand_id}"

        logger.info("Processing pool: %s with targets: %s", pool_name, target_ids)

        pool_folder = output_dir / pool_name
        pool_folder.mkdir(parents=True, exist_ok=True)

        pooled_rows = []
        mapping_lines = []
        row_cursor = 1
        mapping_lines.append(f"Pool/Gene ID: {pool_name}")

        for tid in target_ids:
            target = targets.get(tid)
            if not target:
                logger.warning("Target %s not found in resolved targets", tid)
                continue

            target_label = target['name'].strip().replace(" ", "_")
            if not target_label or target_label.startswith("Custom_"):
                target_label = target['accession']

            logger.info("Processing target: %s (tid=%s)", target_label, tid)

            if individual or len(target_ids) == 1:
                target_dir = pool_folder
            else:
                target_dir = pool_folder / target_label
                target_dir.mkdir(parents=True, exist_ok=True)

            if target.get("raw_sequence"):
                clean_seq = target["raw_sequence"].strip()
                if clean_seq.startswith(">"):
                    lines = clean_seq.split("\n", 1)
                    clean_seq = lines[1].replace("\n", "").replace(" ", "") if len(lines) > 1 else clean_seq
                else:
                    clean_seq = clean_seq.replace("\n", "").replace(" ", "")
                fasta_text = f">{target_label}\n{clean_seq}"
            else:
                logger.info("Fetching sequence from NCBI for: %s", target.get("accession"))
                fasta_text = _fetch_fasta(target["accession"], target["sequence_type"] or "cds")

            fasta_path = target_dir / f"{target_label}.fasta"
            fasta_path.write_text(fasta_text)
            logger.info("Wrote FASTA to: %s", fasta_path)

            homopolymer_max = _parse_optional_int(target.get("homopolymer_max")) or 0
            desired_pairs = _parse_optional_int(target.get("desired_pairs"))
            poly_at = _parse_optional_int(target.get("poly_at_max"))
            poly_gc = _parse_optional_int(target.get("poly_gc_max"))
            delay = _parse_optional_int(target.get("five_prime_delay"))
            soft_min = _parse_optional_int(target.get("soft_min_pairs"))
            gc_range = target.get("gc_range")
            blast_ref = target.get("blast_ref")
            amp = (target.get("amplifier") or "B1").upper()

            logger.info("Target %s options: amp=%s, hp_max=%s, blast_ref=%s",
                        target_label, amp, homopolymer_max, blast_ref)

            result = _run_hcr(
                amp, fasta_path, target_dir, homopolymer_max, desired_pairs,
                gc_range, poly_at, poly_gc, delay, blast_ref, soft_min,
            )
            (target_dir / "hcr_run.log").write_text(result.stdout + "\n" + result.stderr)
            logger.info("Wrote HCR log to: %s", target_dir / "hcr_run.log")

            opool_file = _find_opool_file(target_dir)
            if not opool_file:
                logger.warning("No oPool file found for target: %s", target_label)
                mapping_lines.append(f"{target_label}: No oPool file found")
                if progress is not None:
                    progress["done"] += 1
                continue

            logger.info("Found oPool file: %s", opool_file)

            df = pd.read_excel(opool_file)

            if len(df.columns) >= 2:
                df_std = df.iloc[:, :2].copy()
                if individual:
                    df_std.columns = ["Name", "Sequence"]
                else:
                    df_std.columns = ["Pool name", "Sequence"]
                    df_std["Pool name"] = pool_name

            start_row = row_cursor
            end_row = row_cursor + len(df_std) - 1
            mapping_lines.append(f"{target_label}: rows {start_row}-{end_row} (Amplifier {amp})")
            row_cursor = end_row + 1

            pooled_rows.append(df_std)
            master_rows.append(df_std)

            if progress is not None:
                progress["done"] += 1

        if pooled_rows:
            pooled_df = pd.concat(pooled_rows, ignore_index=True)
            pooled_path = pool_folder / f"{pool_name}_oligos.xlsx"
            pooled_df.to_excel(pooled_path, index=False)
            logger.info("Wrote pooled oligos to: %s", pooled_path)
        else:
            pooled_path = None
            logger.warning("No pooled rows for pool: %s", pool_name)

        mapping_path = pool_folder / "pool_mapping.txt"
        mapping_path.write_text("\n".join(mapping_lines))

        results.append({
            "pool_id": pool_name,
            "path": str(pool_folder),
            "opool": str(pooled_path) if pooled_path else None,
            "mapping": str(mapping_path),
        })

    if individual and master_rows:
        master_df = pd.concat(master_rows, ignore_index=True)
        master_path = output_dir / "MASTER_Bulk_Oligo_Order.xlsx"
        master_df.to_excel(master_path, index=False)

        results.insert(0, {
            "pool_id": "MASTER EXCEL FILE (All Genes)",
            "path": str(output_dir),
            "opool": str(master_path),
            "mapping": "Use this file for bulk IDT 96-well ordering",
        })

    if progress is not None:
        progress["status"] = "done"
    logger.info("=== Batch pool generation complete ===")
    return results


def _run_batch_generation(batch_id: str, pools: dict, individual: bool = False):
    batch = BATCHES.get(batch_id)
    if not batch: return
    progress = BATCH_PROGRESS.get(batch_id)
    try:
        results = _generate_pool_output(batch, pools, progress, individual)
        batch["results"] = results
        if progress is not None: progress["status"] = "done"
    except Exception as exc:
        if progress is not None:
            progress["status"] = "error"
            progress["error"] = str(exc)


@app.post("/batch/generate/{batch_id}")
async def batch_generate(request: Request, batch_id: str, background_tasks: BackgroundTasks):
    batch = BATCHES.get(batch_id)
    if not batch:
        return JSONResponse({"error": "Unknown batch id."}, status_code=404)
    
    payload = await request.json()
    pools = payload.get("pools", {})
    individual = payload.get("individual", False)
    
    if not individual and not pools:
        return JSONResponse({"error": "No pools provided."}, status_code=400)
        
    batch["pools"] = pools
    BATCH_PROGRESS[batch_id] = {"status": "queued", "total": 0, "done": 0, "error": None}
    background_tasks.add_task(_run_batch_generation, batch_id, pools, individual)
    return JSONResponse({"status": "started"})


@app.get("/", response_class=HTMLResponse)
def index(request: Request):
    return templates.TemplateResponse(request=request, name="index.html", context={"request": request})


@app.get("/single", response_class=HTMLResponse)
def single(request: Request):
    return templates.TemplateResponse(request=request, name="single.html", context={"request": request})


@app.get("/batch", response_class=HTMLResponse)
def batch_start(request: Request):
    return templates.TemplateResponse(request=request, name="batch_start.html", context={"request": request})


@app.post("/batch/prepare")
async def batch_prepare(
    request: Request,
    project_name: str = Form(...),
    custom_output_dir: str | None = Form(None),
    upload_file: UploadFile | None = File(None),
    manual_accessions: list[str] | None = Form(None),
    manual_names: list[str] | None = Form(None),
    manual_sequences: list[str] | None = Form(None),
):
    try:
        output_dir = _normalize_output_dir(project_name, custom_output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

        targets: list[dict[str, str]] = []
        source_csv: Path | None = None

        if upload_file and upload_file.filename:
            content = await upload_file.read()
            suffix = Path(upload_file.filename).suffix.lower()
            if suffix == ".csv":
                df = pd.read_csv(io.BytesIO(content))
            elif suffix in {".xlsx", ".xls"}:
                df = pd.read_excel(io.BytesIO(content))
            else:
                raise UserInputError("Upload must be a CSV or XLSX file.")
            targets = _parse_targets_from_dataframe(df)
            source_csv = output_dir / "batch_targets.csv"
            _write_targets_csv(targets, source_csv)
        else:
            acc_list = manual_accessions or []
            name_list = manual_names or []
            seq_list = manual_sequences or []
            
            max_len = max(len(acc_list), len(name_list), len(seq_list))
            
            if max_len == 0:
                raise UserInputError("Provide a CSV/XLSX file or enter targets manually.")
            
            manual_rows = []
            for idx in range(max_len):
                accession = acc_list[idx].strip() if idx < len(acc_list) else ""
                name = name_list[idx].strip() if idx < len(name_list) else ""
                raw_seq = seq_list[idx].strip() if idx < len(seq_list) else ""

                if not accession and not raw_seq:
                    continue
                
                if not accession:
                    accession = name.replace(" ", "_") if name else f"Target_{idx + 1}"
                if not name:
                    name = accession

                manual_rows.append({"accession": accession, "name": name, "raw_sequence": raw_seq})
                
            if not manual_rows:
                raise UserInputError("No valid manual targets provided.")
            
            targets = manual_rows
            source_csv = output_dir / "batch_targets.csv"
            _write_targets_csv(targets, source_csv)

        batch_id = str(uuid4())
        BATCHES[batch_id] = {
            "output_dir": os.fspath(output_dir),
            "targets": targets,
            "source_csv": os.fspath(source_csv) if source_csv else None,
            "options": {},
            "pools": {},
        }

        return JSONResponse({"batch_id": batch_id})
    except UserInputError as exc:
        return JSONResponse({"error": str(exc)}, status_code=400)


@app.get("/batch/edit/{batch_id}", response_class=HTMLResponse)
def batch_edit(request: Request, batch_id: str):
    batch = BATCHES.get(batch_id)
    if not batch:
        return HTMLResponse("Unknown batch id.", status_code=404)
    options = batch.get("options", {})
    transcriptomes = _list_transcriptomes()
    return templates.TemplateResponse(
        request=request,
        name="batch_edit.html",
        context={
            "request": request,
            "batch_id": batch_id,
            "targets": batch["targets"],
            "options": options,
            "transcriptomes": transcriptomes,
        },
    )


@app.post("/batch/edit/{batch_id}")
async def batch_edit_save(request: Request, batch_id: str):
    batch = BATCHES.get(batch_id)
    if not batch:
        return JSONResponse({"error": "Unknown batch id."}, status_code=404)
    form = await request.form()

    apply_to_all = form.get("apply_to_all") == "on"
    batch_options = {
        "sequence_type": form.get("batch_sequence_type") or None,
        "homopolymer_max": form.get("batch_homopolymer_max") or None,
        "amplifier": form.get("batch_amplifier") or None,
        "desired_pairs": form.get("batch_desired_pairs") or None,
        "gc_range": form.get("batch_gc_range") or None,
        "poly_at_max": form.get("batch_poly_at_max") or None,
        "poly_gc_max": form.get("batch_poly_gc_max") or None,
        "five_prime_delay": form.get("batch_five_prime_delay") or None,
        "soft_min_pairs": form.get("batch_soft_min_pairs") or None,
        "blast_ref": form.get("batch_blast_ref") or None,
        "apply_to_all": apply_to_all,
    }

    per_target = []
    targets = batch["targets"]
    for idx, target in enumerate(targets):
        prefix = f"target_{idx}_"
        per_target.append(
            {
                "sequence_type": form.get(prefix + "sequence_type") or None,
                "homopolymer_max": form.get(prefix + "homopolymer_max") or None,
                "amplifier": form.get(prefix + "amplifier") or None,
                "desired_pairs": form.get(prefix + "desired_pairs") or None,
                "gc_range": form.get(prefix + "gc_range") or None,
                "poly_at_max": form.get(prefix + "poly_at_max") or None,
                "poly_gc_max": form.get(prefix + "poly_gc_max") or None,
                "five_prime_delay": form.get(prefix + "five_prime_delay") or None,
                "soft_min_pairs": form.get(prefix + "soft_min_pairs") or None,
                "blast_ref": form.get(prefix + "blast_ref") or None,
            }
        )

    batch["options"] = {"batch": batch_options, "per_target": per_target}
    return JSONResponse({"batch_id": batch_id})


@app.get("/batch/pools/{batch_id}", response_class=HTMLResponse)
def batch_pools(request: Request, batch_id: str):
    batch = BATCHES.get(batch_id)
    if not batch:
        return HTMLResponse("Unknown batch id.", status_code=404)
    targets = _resolve_batch_targets(batch)
    return templates.TemplateResponse(
        request=request,
        name="batch_pools.html",
        context={
            "request": request,
            "batch_id": batch_id,
            "targets": targets,
        },
    )


@app.get("/batch/results/{batch_id}", response_class=HTMLResponse)
def batch_results(request: Request, batch_id: str):
    batch = BATCHES.get(batch_id)
    if not batch:
        return HTMLResponse("Unknown batch id.", status_code=404)
    return templates.TemplateResponse(
        request=request,
        name="batch_results.html",
        context={
            "request": request,
            "batch_id": batch_id,
            "output_dir": batch.get("output_dir"),
            "results": batch.get("results", []),
        },
    )


@app.get("/batch/progress/{batch_id}")
def batch_progress(batch_id: str):
    progress = BATCH_PROGRESS.get(batch_id)
    if not progress:
        return JSONResponse({"status": "unknown"}, status_code=404)
    return JSONResponse(progress)


# === Transcriptome management endpoints ===

@app.get("/transcriptomes")
def list_transcriptomes():
    """List all registered transcriptome files."""
    return JSONResponse({"transcriptomes": _list_transcriptomes()})


@app.post("/transcriptomes/register")
async def register_transcriptome(filepath: str = Form(...)):
    """Register a transcriptome file by copying it to the local inputs directory."""
    try:
        local_path = _register_transcriptome(filepath)
        return JSONResponse({
            "success": True,
            "name": local_path.name,
            "path": str(local_path)
        })
    except UserInputError as exc:
        return JSONResponse({"error": str(exc)}, status_code=400)


@app.post("/transcriptomes/upload")
async def upload_transcriptome(file: UploadFile = File(...)):
    """Upload a transcriptome file directly."""
    if not file.filename:
        return JSONResponse({"error": "No file provided"}, status_code=400)
    
    # Validate it's a FASTA-like file
    suffix = Path(file.filename).suffix.lower()
    if suffix not in {".fasta", ".fa", ".fna", ".faa"}:
        return JSONResponse({"error": "File must be a FASTA file (.fasta, .fa, .fna)"}, status_code=400)
    
    local_path = TRANSCRIPTOMES_DIR / file.filename
    
    # Read and save
    content = await file.read()
    local_path.write_bytes(content)
    
    logger.info("Uploaded transcriptome: %s (%d bytes)", file.filename, len(content))
    
    return JSONResponse({
        "success": True,
        "name": file.filename,
        "path": str(local_path),
        "size_mb": len(content) / (1024 * 1024)
    })


@app.post("/probe-count")
def probe_count(payload: ProbeCountRequest):
    try:
        # Check for raw sequence first
        if payload.raw_sequence and payload.raw_sequence.strip():
            clean_seq = payload.raw_sequence.strip()
            fasta_text = clean_seq if clean_seq.startswith(">") else f">Custom_Sequence\n{clean_seq}"
        
        elif payload.target_id and payload.target_id.strip():
            if payload.sequence_type not in {"cds", "mrna"}:
                raise UserInputError("Sequence type must be CDS or mRNA.")
            _setup_entrez(payload.ncbi_email, payload.ncbi_api_key, require_email=False)
            fasta_text = _fetch_fasta(payload.target_id.strip(), payload.sequence_type)
        
        else:
            raise UserInputError("Target ID or Raw Sequence is required.")

        sequences = _extract_sequences(fasta_text)
        total = sum(_compute_probe_count(seq, payload.homopolymer_max) for seq in sequences)
        
        return JSONResponse(
            {
                "count": total,
                "records": len(sequences),
            }
        )
    except UserInputError as exc:
        return JSONResponse({"error": str(exc)}, status_code=400)
    except Exception as exc:
        return JSONResponse({"error": str(exc)}, status_code=500)


@app.post("/run", response_class=HTMLResponse)
def run(
    request: Request,
    project_name: str = Form(...),
    custom_output_dir: str | None = Form(None),
    target_id: str | None = Form(None),
    raw_sequence: str | None = Form(None),
    sequence_type: str = Form("cds"),
    amplifier: str = Form("B1"),
    homopolymer_max: int = Form(...),
    desired_pairs: int | None = Form(None),
    gc_range: str | None = Form(None),
    poly_at_max: int | None = Form(None),
    poly_gc_max: int | None = Form(None),
    five_prime_delay: int | None = Form(None),
    blast_ref: str | None = Form(None),
    soft_min_pairs: int | None = Form(None),
    ncbi_email: str = Form(""),
    ncbi_api_key: str = Form(""),
):
    try:
        output_dir = _normalize_output_dir(project_name, custom_output_dir)
        output_dir.mkdir(parents=True, exist_ok=True)

        if raw_sequence and raw_sequence.strip():
            clean_seq = raw_sequence.strip()
            probe_name = project_name.strip().replace(" ", "_") if project_name.strip() else "Custom_Target"
            if clean_seq.startswith(">"):
                lines = clean_seq.split("\n", 1)
                clean_seq = lines[1].replace("\n", "").replace(" ", "") if len(lines) > 1 else clean_seq
            else:
                clean_seq = clean_seq.replace("\n", "").replace(" ", "")
            fasta_text = f">{probe_name}\n{clean_seq}"
        elif target_id and target_id.strip():
            _setup_entrez(ncbi_email, ncbi_api_key, require_email=True)
            fasta_text = _fetch_fasta(target_id.strip(), sequence_type)
        else:
            raise UserInputError("You must provide either a Target ID or a Raw Sequence.")

        fasta_path = output_dir / f"{probe_name}.fasta"
        fasta_path.write_text(fasta_text)

        result = _run_hcr(
            amplifier.strip().upper(),
            fasta_path,
            output_dir,
            homopolymer_max,
            desired_pairs,
            gc_range.strip() if gc_range else None,
            poly_at_max,
            poly_gc_max,
            five_prime_delay,
            blast_ref.strip() if blast_ref else None,
            soft_min_pairs,
        )

        log_path = output_dir / "hcr_run.log"
        log_path.write_text(result.stdout + "\n" + result.stderr)

        zip_base = output_dir / "hcr_output"
        zip_path = Path(shutil.make_archive(os.fspath(zip_base), "zip", root_dir=output_dir))

        job_id = str(uuid4())
        JOBS[job_id] = {
            "zip_path": os.fspath(zip_path),
            "output_dir": os.fspath(output_dir),
            "stdout": result.stdout,
            "stderr": result.stderr,
        }

        return templates.TemplateResponse(
            request=request,
            name="result.html",
            context={
                "request": request,
                "job_id": job_id,
                "output_dir": os.fspath(output_dir),
                "stdout": result.stdout,
                "stderr": result.stderr,
            },
        )
    except UserInputError as exc:
        return templates.TemplateResponse(
            request=request,
            name="single.html",
            context={"request": request, "error": str(exc)},
            status_code=400,
        )


@app.get("/download/{job_id}")
def download(job_id: str):
    job = JOBS.get(job_id)
    if not job:
        return HTMLResponse("Unknown job id.", status_code=404)
    return FileResponse(
        job["zip_path"],
        filename=Path(job["zip_path"]).name,
        media_type="application/zip",
    )


