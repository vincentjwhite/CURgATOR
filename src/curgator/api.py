#!/usr/bin/env python
# coding: utf-8

# In[ ]:

import os
import shutil
import uuid
import json
import zipfile
import tempfile

from fastapi import FastAPI, UploadFile, File, Form
from fastapi.responses import FileResponse, JSONResponse
from fastapi.staticfiles import StaticFiles
from curgator.pipeline import run_pipeline_from_csv
from curgator.job_manager import submit_job
from pathlib import Path

app = FastAPI()

base_dir = Path(__file__).resolve().parents[2]
web_dir = base_dir / "src" / "web"
status_dir = base_dir / "status"
jobs_dir = base_dir / "jobs"
tmp_dir = base_dir / "src" / "tmp"

# serve static assets (css/js if needed later)
app.mount("/static", StaticFiles(directory=str(web_dir)), name="static")

# -------------------
# PAGES
# -------------------

@app.get("/")
def home():
    return FileResponse(str(web_dir / "index.html"))

@app.get("/about")
def about():
    return FileResponse(str(web_dir / "about.html"))

@app.get("/runpage")
def runpage():
    return FileResponse(str(web_dir / "run.html"))

@app.get("/dashboard")
def dashboard():
    return FileResponse(str(web_dir / "dashboard.html"))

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

    suffix = Path(file.filename or "upload.csv").suffix or ".csv"
    with tempfile.NamedTemporaryFile(delete=False, suffix=suffix, prefix="curgator_") as tmp_file:
        shutil.copyfileobj(file.file, tmp_file)
        input_path = tmp_file.name

    job_id = submit_job(input_path, job_name=job_name, selected_fps_list=selected_fps_list)

    return {
        "job_id": job_id,
        "status_url": f"/status/{job_id}",
        "download_url": f"/download/{job_id}"
    }

@app.get("/status/{job_id}")
def get_status(job_id: str):

    path = str(status_dir / f"{job_id}.json")

    if not os.path.exists(path):
        return {"status": "unknown"}

    with open(path, "r") as f:
        return json.load(f)

@app.get("/download/{job_id}")
def download(job_id: str):
    zip_path = str(jobs_dir / job_id / f"{job_id}.zip")

    if not os.path.isfile(zip_path):
        return {"error": "file not ready"}

    return FileResponse(
        zip_path,
        media_type="application/zip",
        filename=f"{job_id}.zip"
    )

@app.get("/jobs")
def get_jobs():
    jobs = []

    if not status_dir.exists():
        return []

    for f in status_dir.glob("*.json"):
        try:
            d = json.loads(f.read_text())

            jobs.append({
                "job_id": d.get("job_id"),
                "job_name": d.get("job_name"),
                "status": d.get("status"),
                "submitted_time": d.get("submitted_time"),
                "completed_time": d.get("completed_time")
            })
        except Exception as e:
            print (f"[STATUS PARSE ERROR] {f}: {e}")
            continue

    return sorted(jobs, key=lambda x: x.get("submitted_time") or "", reverse=True)

@app.get("/job/{job_id}/summary")
def get_job_summary(job_id: str):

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


