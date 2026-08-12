# RNA-seq analysis code for the BCAS + acrolein mouse model

[简体中文](README.md)

This repository contains only the RNA-seq bioinformatics code developed by our analysis team. Behavioral, pathological, immunostaining, Western blot, 16S, and figures produced by other teams are outside its scope. Manuscript figures and real study data are not included at this stage.

The RNA-seq data will be deposited in NCBI GEO. The current placeholder is `GSEXXXXXX`. Files under `data/manifests/` are schema-only templates and contain no real FASTQ paths, checksums, or expression values.

The code covers Salmon/tximport quantification, T1 factorial and T2 two-group edgeR analyses, fgsea pathway analyses, cGAS-STING summaries, cross-dataset KEGG projection, sample-specific networks, and Figure 7 plotting. T1 and T2 are independent animal cohorts rather than repeated observations.

```bash
mamba env create -f environment/environment.yml
python3 tests/validate_repository.py .
python3 tests/validate_repository.py . --release
```

The release gate intentionally fails while the GEO and GitHub placeholders remain unresolved. Code is available under the MIT License.
