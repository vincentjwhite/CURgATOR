#!/usr/bin/env python
# coding: utf-8

# In[ ]:


import os
import zipfile

def zip_output(output_dir: str, zip_name: str = None):
    if zip_name is None:
        zip_name = output_dir.rstrip("/").rstrip("\\") + ".zip"

    with zipfile.ZipFile(zip_name, "w", zipfile.ZIP_DEFLATED) as zipf:
        for root, _, files in os.walk(output_dir):
            for file in files:
                full_path = os.path.join(root, file)
                rel_path = os.path.relpath(full_path, output_dir)
                zipf.write(full_path, rel_path)

    return zip_name

def write_summary(path, summary_text):
    with open(path, "w", encoding="utf-8") as f:
        if isinstance(summary_text, str):
            f.write(summary_text)
        else:
            for line in summary_text:
                f.write(str(line) + "\n")


