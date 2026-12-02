# Clean Beer, Broken Genes

**Tracing how brewing yeasts lost the clove flavor**

**Initial release (v1.0.0, December 2026).**

<!-- DOI badge goes here once Zenodo mints it: [![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.XXXXXXX.svg)](https://doi.org/10.5281/zenodo.XXXXXXX) -->

Data, analysis code and tests for a BCH 339N Bioinformatics (UT Austin, Fall 2026) group project on how
domesticated *Saccharomyces cerevisiae* lost the clove-like phenolic off-flavor (4-vinylguaiacol) through
loss-of-function mutations in *PAD1* and *FDC1*.

**Main findings** (every number is produced by the code and stored in `results/results.json`):
- Predicted POF− genotypes: 77 of 126 domesticated beverage strains vs 2 of 35 wild, wine and bioethanol strains; the enrichment holds within population clades (Cochran–Mantel–Haenszel test).
- 8 distinct loss-of-function mutations that add up to at least 4 separate losses (ale/Beer 1, saké/shochu, single wine and lab strains); Beer 2 may add one more through a late stop codon.
- Every common *FDC1* allele stops before all prFMN-, Mn²⁺- and active-site residues of Fdc1 (PDB 4ZAC).
- Genotype predicts the laboratory phenotype of Gallone *et al.* 2016 with 77% sensitivity and 86% specificity.
- Maltose-transporter copy number (1,011 genomes) shows gene-level trade-offs, not a net gain; the two lager assemblies carry no *S. eubayanus* copy of *PAD1*/*FDC1*.

The paper:
- **Main paper** (sections 1–6, 10 pages): [`paper/BCH339N_Sperling_main_paper.pdf`](paper/BCH339N_Sperling_main_paper.pdf)
- **Extended paper** (main paper plus supplementary material, Extended Data and all custom code): [`paper/BCH339N_Sperling_extended_paper.pdf`](paper/BCH339N_Sperling_extended_paper.pdf)

## Reproduce

You need Python 3.13, Git and an internet connection. Nothing has to be downloaded by hand.

**Windows (PowerShell)**
```powershell
git clone https://github.com/Samburger4me/clean-beer-broken-genes.git
cd clean-beer-broken-genes
py -3.13 -m venv .venv
.venv\Scripts\Activate.ps1
pip install -r requirements.txt
python run_all.py
python -m pytest tests
```

**macOS / Linux**
```bash
git clone https://github.com/Samburger4me/clean-beer-broken-genes.git
cd clean-beer-broken-genes
python3.13 -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python run_all.py
python -m pytest tests
```

(With conda instead: `conda env create -f environment.yml && conda activate yeastflavor`, then the last two commands.)

`run_all.py` runs every step, rewrites `notebooks/BCH339N_Brewing_Yeast_Flavor.ipynb`, the figures and
`results/results.json`, and ends with `results/results.json: 327 keys; 0 cells with errors`. To check that you got
the same results, run `git status`: `results/results.json` should not be listed as changed. Figure PDFs may show as
changed because they store the time they were drawn, and on the first run the notebook also shows as changed
because it records the "downloaded ..." messages. `pytest` should report `7 passed`.

**What gets downloaded.** The NCBI sequences, BLAST tables, structures and lager data are already in `data/`, so
no NCBI searches are run. Four published supplementary files are too large to keep in Git (`data/raw/` is
git-ignored); on the first run the code downloads them itself and checks each against the SHA-256 in
`data/MANIFEST.csv`:

| File (saved to) | Source |
|---|---|
| `data/raw/external/gallone2016/mmc1.xlsx` (Table S1, strains) | Gallone *et al.* 2016, via Europe PMC (PMC5018251) |
| `data/raw/external/gallone2016/mmc5.xlsx` (Table S5, phenotypes) | Gallone *et al.* 2016, via Europe PMC (PMC5018251) |
| `data/raw/external/peter2018_1002genomes/genesMatrix_CopyNumber.tab.gz` | 1002genomes.u-strasbg.fr/files/ |
| `data/raw/external/peter2018_nature_supp/41586_2018_30_MOESM3_ESM.xls` (Table S1) | Peter *et al.* 2018, *Nature* supplementary information |

The first run takes about 15–20 minutes because Europe PMC is slow to serve the Gallone files; later runs take about
3 minutes. If a download keeps failing, download the file yourself from the source in `data/MANIFEST.csv` and put it
at the path above (for Europe PMC, unzip the supplementary-files zip and keep only the named file).

Only if you delete the cached NCBI data in `data/` will the code query NCBI again; then set a contact email first
(`$env:NCBI_EMAIL = "you@example.org"` in PowerShell, `export NCBI_EMAIL=you@example.org` in bash). Live NCBI
results can differ from ours because the databases keep growing.

## Layout

| Path | Contents |
|---|---|
| `run_all.py` | runs every step in order (one shared namespace), writes `notebooks/*.ipynb` and `results/results.json` |
| `src/yeastflavor/NN_*.py` | analysis steps, notebook-style cells (`# %%`), run in order |
| `data/` | cached inputs, `MANIFEST.csv` (source, URL/accession, date, checksum), `results/` derived tables |
| `figures/main/` | Figures 1–6 (PDF + 300-dpi PNG); `figures/` and `figures/extended/` hold Extended Data |
| `paper/` | main paper and extended paper (PDF) |
| `tests/` | LOF caller, phylogeny and structure self-checks; `results.json` cross-checks |

## Figure → script map

| Figure | Script |
|---|---|
| Fig. 1–6 | `src/yeastflavor/12_main_figures.py` |
| Extended Data 1–2 (variant tracks, LOF alignment windows) | `03_variant_calling.py` |
| Extended Data 3–5, 9 (identity heatmap, trees, PCA/k-means, assembly CN) | `04_phylogeny_clustering_cnv.py` |
| Extended Data 6–7 (contact map, missense distances) | `05_structural_analysis.py` |
| Extended Data 8 (1,011-genome CN) | `09_cnv_1011_genomes.py` |
| lager subgenome grid | `10_lager_eubayanus_subgenome.py` |

## Data sources

S288C reference (NCBI RefSeq); NCBI core_nt BLAST hits (*S. cerevisiae* txid4932, *S. pastorianus* txid27292);
Gallone *et al.* 2016 genomes (BioProject PRJNA323691) and supplementary Tables S1/S5; 1,011 Yeast Genomes copy-number
matrix and Table S1 (Peter *et al.* 2018); PDB 4ZAC; AlphaFold AF-P33751-F1; UniProt Q03034/P33751; *S. eubayanus*
FM1318 (GCF_001298625.1); lager assemblies GCA_011022315.1 and GCA_056824455.1. Full list with checksums in `data/MANIFEST.csv`.

## License and citation

Code: MIT (`LICENSE`). Generated data tables and figures: CC-BY-4.0. Please cite via `CITATION.cff`.
Generative-AI use is described in the paper's Methods (Claude, Anthropic).
