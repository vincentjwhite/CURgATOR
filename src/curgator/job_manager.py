#!/usr/bin/env python
# coding: utf-8

# In[ ]:

import threading
import queue
import uuid
import os
import gc
import json
import time
import shutil
from dataclasses import dataclass
from datetime import datetime, timedelta
from curgator.pipeline import run_pipeline_from_csv
from pathlib import Path

base_dir = Path(__file__).resolve().parents[2]
status_dir = base_dir / "status"
jobs_dir = base_dir / "jobs"

os.makedirs(status_dir, exist_ok=True)

RETENTION_HOURS = float(os.getenv("CURGATOR_RETENTION_HOURS", "24"))
CLEANUP_INTERVAL_SECONDS = 600  # check every 10 minutes

# JOB MODEL
@dataclass
class Job:
    job_id: str
    job_name: str
    csv_bytes: bytes
    status_path: str
    output_dir: str
    selected_fps_list: list = None

# GLOBAL QUEUE
job_queue = queue.Queue()
worker_started = False

def safe_load_json(path, default):
    if not os.path.exists(path):
        return default

    try:
        with open(path, "r") as f:
            content = f.read().strip()
        if not content:
            return default

        return json.loads(content)

    except json.JSONDecodeError:
        return default


def get_queue_position(job_id: str):
    with job_queue.mutex:
        for idx, job in enumerate(job_queue.queue, start=1):
            if job.job_id == job_id:
                return idx
    return None

def write_status(job: Job, status: str):
    
    existing = safe_load_json(job.status_path, {})

    submitted_time = existing.get("submitted_time")
    if not submitted_time:
        submitted_time = datetime.now().isoformat()

    completed_time = existing.get("completed_time")
    
    if status in ["completed", "failed"] and completed_time is None:
        completed_time = datetime.now().isoformat()

    tmp_path = f"{job.status_path}.tmp"
    with open(tmp_path, "w") as f:
        json.dump({
            "job_id": job.job_id,
            "job_name": job.job_name,
            "status": status,
            "submitted_time": submitted_time,
            "completed_time": completed_time
        }, f)
    os.replace(tmp_path, job.status_path)

# WORKER LOOP
def worker():
    while True:
        try: 
            job = job_queue.get()
            try:
                write_status(job, "running")
                zip_path = run_pipeline_from_csv(job.csv_bytes, job.output_dir, job.job_id, selected_fps_list=job.selected_fps_list)

                if not zip_path or not os.path.exists(zip_path):
                    raise FileNotFoundError(f"Missing pipeline output: {zip_path}")

                final_zip = Path(job.output_dir) / f"{job.job_id}.zip"
                zip_path = Path(zip_path)

                if zip_path != final_zip:
                    shutil.move(str(zip_path), str(final_zip))

                write_status(job, "completed")

            except Exception as e:
                write_status(job, "failed")
                print (f"[JOB ERROR] {job.job_id}: {e}")

            finally:
                job.csv_bytes = None
                gc.collect()

            job_queue.task_done()
        except Exception as e:
            print(f"[WORKER CRASH RECOVERED]: {e}")
            time.sleep(1)

def cleanup_expired_jobs():
    cutoff = datetime.now() - timedelta(hours=RETENTION_HOURS)

    for status_file in status_dir.glob("*.json"):
        try:
            data = safe_load_json(str(status_file), {})
            if data.get("status") not in ("completed", "failed"):
                continue

            completed_time = data.get("completed_time")
            if not completed_time:
                continue

            if datetime.fromisoformat(completed_time) <= cutoff:
                job_id = data.get("job_id") or status_file.stem
                job_dir = jobs_dir / job_id
                if job_dir.exists():
                    shutil.rmtree(job_dir, ignore_errors=True)
                status_file.unlink(missing_ok=True)
                print(f"[CLEANUP] Purged expired job {job_id}")
        except Exception as e:
            print(f"[CLEANUP ERROR] {status_file.name}: {e}")

def cleanup_worker():
    while True:
        cleanup_expired_jobs()
        time.sleep(CLEANUP_INTERVAL_SECONDS)

# START WORKER ONCE
def start_worker():
    global worker_started
    if worker_started:
        return

    t = threading.Thread(target=worker, daemon=True)
    t.start()
    if RETENTION_HOURS > 0:
        c = threading.Thread(target=cleanup_worker, daemon=True)
        c.start()
    worker_started = True

# SUBMIT JOB
def submit_job(csv_bytes: bytes, job_name: str = None, selected_fps_list = None):
    job_id = str(uuid.uuid4())

    if not job_name:
        job_name = f"job_{job_id[:8]}"

    job_output_dir = jobs_dir / job_id
    os.makedirs(job_output_dir, exist_ok=True)

    status_path = str(status_dir / f"{job_id}.json")

    job = Job(
        job_id=job_id,
        job_name=job_name,
        csv_bytes=csv_bytes,
        status_path=status_path,
        output_dir=str(job_output_dir),
        selected_fps_list=selected_fps_list
    )

    write_status(job, "queued")
    job_queue.put(job)

    return job_id

start_worker()

