#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import argparse
import os
from curgator.pipeline import run_pipeline_from_csv

def cmd_run(args):
    input_csv = os.path.abspath(args.input)
    output_dir = os.path.abspath(args.output)

    print("\n==== Luesch Lab CURgATOR Pipeline ====")
    print(f"Input:  {input_csv}")
    print(f"Output: {output_dir}")

    try:
        zip_dir = run_pipeline_from_csv(input_csv, output_dir)
    except Exception as e:
        print(f"\nCompound preprocessing failed: \n{e}")
        raise

    print("\nCompound preprocessing successfully completed! Go Med Chem Gators!")
    print(f"Ouput .zip folder: {zip_dir}")

def main():
    parser = argparse.ArgumentParser(prog="curgator", description="CURgATOR Compound Preprocessing Pipeline")
    parser.add_argument("--version", action="version", version="0.1.0")

    subparsers = parser.add_subparsers(dest="command", required=True)

    run_cmd = subparsers.add_parser("run")
    run_cmd.add_argument("--input", required=True, help="Path to input .CSV file")
    run_cmd.add_argument("--output", required=True, help="Path to pipeline output location")
    run_cmd.set_defaults(func=cmd_run)

    args = parser.parse_args()
    args.func(args)

if __name__ == "__main__":
    main()

