#!/usr/bin/env python
# coding: utf-8

import argparse
import os
from datetime import datetime
from curgator.pipeline import run_pipeline_from_csv

FP_CHOICES = [
    "ecfp4_binary",
    "ecfp4_count",
    "ecfp6_binary",
    "ecfp6_count",
    "ap_binary",
    "ap_count",
    "map4c",
    "map6c",
]


def cmd_run(args):
    input_csv = os.path.abspath(args.input)
    output_dir = os.path.abspath(args.output)
    job_id = args.job_id or f"cli_{datetime.now().strftime('%Y%m%d_%H%M%S')}"
    selected_fps = args.fps if args.fps else list(FP_CHOICES)

    print("\n==== The CURgATOR Pipeline ====")
    print(f"Input:  {input_csv}")
    print(f"Output: {output_dir}")
    print(f"Job ID: {job_id}")
    print(f"FPs:    {selected_fps if selected_fps else 'All (default)'}")

    try:
        zip_dir = run_pipeline_from_csv(
            input_csv,
            output_dir,
            job_id,
            selected_fps_list=selected_fps,
        )
    except Exception as e:
        print(f"\nCompound preprocessing failed: \n{e}")
        raise

    print("\nCompound preprocessing successfully completed!")
    print(f"Output .zip folder: {zip_dir}")


def main():
    parser = argparse.ArgumentParser(prog="curgator", description="CURgATOR Compound Preprocessing Pipeline")
    parser.add_argument("--version", action="version", version="0.1.0")

    subparsers = parser.add_subparsers(dest="command", required=True)

    run_cmd = subparsers.add_parser("run")
    run_cmd.add_argument("--input", required=True, help="Path to input .CSV file")
    run_cmd.add_argument("--output", required=True, help="Path to pipeline output location")
    run_cmd.add_argument("--job-id", default=None, help="Optional job identifier (defaults to timestamp)")
    run_cmd.add_argument(
        "--fps",
        nargs="+",
        choices=FP_CHOICES,
        default=None,
        help=f"Fingerprint types to generate (choices: {', '.join(FP_CHOICES)}; default: all)",
    )
    run_cmd.set_defaults(func=cmd_run)

    args = parser.parse_args()
    args.func(args)


if __name__ == "__main__":
    main()