#!/usr/bin/env python
# coding: utf-8

# In[ ]:

import os
import uuid
import json
import zipfile

from fastapi import FastAPI, UploadFile, File, Form, HTTPException
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from curgator.pipeline import run_pipeline_from_csv
from curgator.job_manager import submit_job, safe_load_json, get_queue_position
from pathlib import Path

app = FastAPI()

def validate_job_id(job_id: str):
    try:
        uuid.UUID(job_id)
    except ValueError:
        raise HTTPException(status_code=400, detail="Invalid job_id")

base_dir = Path(__file__).resolve().parents[2]
status_dir = base_dir / "status"
jobs_dir = base_dir / "jobs"

# serve static assets (css/js if needed later)
app.mount("/static", StaticFiles(directory=str(base_dir / "src/curgator/web")), name="static")


# -------------------
# PAGES
# -------------------

@app.get("/")
def home():
    return FileResponse(str(base_dir / "src/curgator/web/index.html"))

@app.get("/about")
def about():
    return FileResponse(str(base_dir / "src/curgator/web/about.html"))

@app.get("/runpage")
def runpage():
    return FileResponse(str(base_dir / "src/curgator/web/run.html"))

@app.get("/dashboard")
def dashboard():
    return FileResponse(str(base_dir / "src/curgator/web/dashboard.html"))

# -------------------
# PIPELINE ENDPOINT
# -------------------

@app.post("/run")
def run_pipeline(file: UploadFile = File(...), job_name: str = Form(None), selected_fps_list: str = Form(None)):

    if selected_fps_list:
        try:
            selected_fps_list = json.loads(selected_fps_list)
        except Exception:
            selected_fps_list = None
            
    csv_bytes = file.file.read()
    job_id = submit_job(csv_bytes, job_name=job_name, selected_fps_list=selected_fps_list)
    
    return {
        "job_id": job_id,
        "status_url": f"/status/{job_id}",
        "download_url": f"/download/{job_id}"
    }

@app.get("/status/{job_id}")
def get_status(job_id: str):
    validate_job_id(job_id)
    path = str(status_dir / f"{job_id}.json")

    if not os.path.exists(path):
        return {"status": "unknown"}

    data = safe_load_json(path, {"status": "unknown"})
    if data.get("status") == "queued":
        data["queue_position"] = get_queue_position(job_id)
    return data

@app.get("/download/{job_id}")
def download(job_id: str):
    validate_job_id(job_id)
    zip_path = str(jobs_dir / job_id / f"{job_id}.zip")

    if not os.path.isfile(zip_path):
        return {"error": "file not ready"}

    return FileResponse(
        zip_path,
        media_type="application/zip",
        filename=f"{job_id}.zip"
    )

@app.get("/jobs")
def get_jobs(job_ids: str = None):
    jobs = []

    if not status_dir.exists() or not job_ids:
        return []

    requested_ids = [jid.strip() for jid in job_ids.split(",") if jid.strip()]

    for jid in requested_ids:
        try:
            uuid.UUID(jid)
        except ValueError:
            continue

        f = status_dir / f"{jid}.json"
        if not f.exists():
            continue

        try:
            d = json.loads(f.read_text())

            jobs.append({
                "job_id": d.get("job_id"),
                "job_name": d.get("job_name"),
                "status": d.get("status"),
                "queue_position": get_queue_position(d.get("job_id")) if d.get("status") == "queued" else None,
                "submitted_time": d.get("submitted_time"),
                "completed_time": d.get("completed_time")
            })
        except Exception as e:
            print (f"[STATUS PARSE ERROR] {f}: {e}")
            continue

    return sorted(jobs, key=lambda x: x.get("submitted_time") or "", reverse=True)

@app.get("/job/{job_id}/summary")
def get_job_summary(job_id: str):
    validate_job_id(job_id)
    zip_path = jobs_dir / job_id / f"{job_id}.zip"

    if not zip_path.exists():
        return {"error": "zip not found"}

    try:
        with zipfile.ZipFile(zip_path, "r") as z:
            with z.open("pipeline_summary.txt") as f:
                content = f.read().decode("utf-8")

        return {
            "job_id": job_id,
            "summary": content
        }

    except KeyError:
        return {"Error": "summary not found in zip"}


