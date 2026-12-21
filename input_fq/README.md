# Raw reads

The reads of the 42 samples in `samplesheet.csv` are in NCBI BioProject
[PRJNA1545726](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1545726); `sra_runs.tsv` gives the SRA run and BioSample of
each sample. Download them into this folder with the file names expected by the samplesheet:

```text
input_fq/<sample>_1.fq.gz
input_fq/<sample>_2.fq.gz
```

Sample names are `Day<day>_<group><colony>` (baseline: `Day0_<colony>`; group `C` moonlight control, `T` dark cue).
Day, treatment, colony and sex of each sample: `sample_metadata.tsv`.
