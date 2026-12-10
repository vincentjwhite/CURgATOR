# The CURgATOR



## Overview



The CURgATOR is a fast, stereo-aware, 10-stage cheminformatics pipeline for use with all compounds, ranging from small molecules to complex peptidic natural products. To improve user accessibility, The CURgATOR is designed to accept minimal input (SMILES and InChI) and can be accessed via public webapp at **add link** or implemented on your local machine via CLI or uvicorn launch. The CURgATOR generates a wealth of information including a total of 17 descriptors, 5 standard 1D representations, and up to 8 2D fingerprint types including ECFP4 Binary, ECFP4 Count, ECFP6 Binary, ECFP6 Count, AP Binary, AP Count, MAP4C, and MAP6C.



### 10-Stages of The CURgATOR



1. Removal of Compounds with Missing SMILES or InChI
2. Pre-Standardization Deduplication
3. Pre-Standardization Structural Complexity Filter
4. Standardization
5. Post-Standardization Deduplication
6. Post-Standardization Structural Complexity Filter
7. Physicochemical Feature Calculation
8. Extreme Compound Filter
9. Fingerprint Generation
10. Provenance Restoration



If you have used The CURgATOR and found it useful, please cite the following article: **Add DOI/Preprint Info**



**If you have any questions, comments, or concerns regarding The CURgATOR please open a new issue and I will respond as soon as possible!**



## Installation



If you desire to run The CURgATOR on your local machine, you will have to install the repository which is accessible via GitHub. Please see below for instructions!



1. Clone the repository:

```bash
git clone https://github.com/vincentjwhite/CURgATOR.git
```



2. Navigate to the project folder:

```bash
cd <enter base path of the cloned repository>\CURgATOR
```



3. Clone the npcentric environment to confer required packages and dependencies:

```bash
conda env create -f npcentric.yml
```



4. Activate newly cloned npcentric environment:

```bash
conda activate npcentric
```



5. Install The CURgATOR from the local repository directory:

```bash
pip install --no-build-isolation --no-deps -e .
```



Alternatively, if you already have an environment with the necessary dependencies installed, you can activate that environment, navigate to the cloned CURgATOR repository and install the package then:



```bash
conda activate <your-environment>

cd /path/to/CURgATOR

pip install --no-build-isolation --no-deps -e .
```



## Using The CURgATOR



As mentioned previously, The CURgATOR can be accessed as a CLI tool or through uvicorn launch where it will be hosted on your local machine. Below are instructions on how to do both.



### Using The CURgATOR through uvicorn



1. Navigate to the src folder:

```bash
cd <enter base path of the cloned repository>\src
```



2. Start the local server:

```bash
python -m uvicorn curgator.api:app --reload --host 127.0.0.1 --port 8000
```



3. Open the browser and navigate to http://127.0.0.1:8000



### Using The CURgATOR through CLI



1. Run the pipeline with input .csv (Must contain SMILES and InChI columns at a minimum) and a specified output directory:

```bash

python -m curgator.cli run --input "path\to\input.csv" --output "path\to\output_directory"

```



**NOTE:** Optional arguments include:



* **--job-id** : Users can specify a job ID if desired although a default timestamped ID will be generated if not specified.



* **--fps** : Users can select a smaller subset of the 8 fingerprint types available in THE CURgATOR. These should be provided as a space separated list. Options include ecfp4_binary, ecfp4_count, ecfp6_binary, ecfp6_count, ap_binary, ap_count, map4c, or map6c.



Example run command with selected fingerprints:

```bash
python -m curgator.cli run --input "path\to\input" --output "path\to\output_directory" --fps ecfp4_binary map4c
```

## License

This project is licensed under the MIT License — see the [LICENSE](LICENSE) file for details.

