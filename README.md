# Lemmus

English · [简体中文](README.zh-CN.md)

Lemmus quantifies single-cell RNA from paired FASTQs. It produces a per-library gene-count matrix, calls droplet cells independently of DNA, and can associate the resulting cells with Alopex methylation data. Cabernet also supports targeted DARLIN lineage libraries.

[Choose a protocol](#choose-a-protocol) · [Install and prepare references](#install-and-prepare-references) · [Configure and import](#configure-and-import) · [Run and recover](#run-and-recover) · [Outputs and joint QC](#outputs-and-joint-qc)

## Choose a protocol

Set one `pipeline_mode` per project.

| Protocol | Paired-read geometry | RNA processing | Cross-modal identity |
| --- | --- | --- | --- |
| `DD-MET3` | 3′ DDV2. R1 is CB17 + UMI12, R2 is cDNA. | `fw`, P3CB whitelist of 1,474,560 ACGT17 barcodes, three sequential R2 adapter trims. | Official `gex_cb,m_cb` pairs within the linked raw library. |
| `DD-MET5` | 5′. R1 is CB17 + UMI12, R2 is cDNA. | `rc`, U3CB whitelist of 829,440 AGT17 barcodes, four sequential R2 adapter trims. | Exact shared CB17 within the linked raw library. |
| `cabernet` | Plate-based 3′ RNA. R1 is cDNA, R2 is CB8/10 + UMI8. | Project barcode map, `both` orientations by default. DARLIN is available. | Canonical library and plate identity. |

Both DD routes retain the first 29 R1 bases and require at least 60 bases of R2 after trimming. The first three R2 steps trim the 5′ sequencing adapter, 3′ poly(A) and 5′ template-switch sequence. DD-MET5 also trims its short 3′ adapter. Quantification uses simpleaf, piscem and alevin-fry with unique Hamming-1 barcode correction and `parsimony-gene` resolution. Gene counts are native integers. Both DD routes retain the background with `min_reads=1` and use independent emptyDrops calling (lower 100, 10,000 iterations, seed 1, FDR ≤0.001). [Official chemistry definitions](https://github.com/seekgene/SeekSoulMethyl/blob/v2.2.1/dependence/seeksoultools/utils/chemistry.py)

## Install and prepare references

1. Clone the release with `git clone --branch v6.19 --single-branch https://github.com/Felix-owo/Lemmus.git`. Install Conda, Git and the platform build tools. Keep projects outside the Pipeline tree. Doctor maintains the control, rules, calling and atlas environments and verifies the native quantifier.
2. Place uncompressed `hg38.fa`, `hg38.genes.gtf`, `mm10.fa` and `mm10.genes.gtf` under `resources/reference_source/`. Use matched assemblies and annotations, GENCODE v48 for GRCh38 and M25 for GRCm38. Doctor builds the `pg45s` reference with a species-specific 45S competitor, a two-column transcript-to-gene map and a piscem index under `resources/<species>_reference/pg45s/`. To build from explicit files, use `core/doctor.sh reference mm10 --fasta /path/mm10.fa --gtf /path/mm10.gtf`. [GRCh38 GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_48/gencode.v48.annotation.gtf.gz) · [GRCm38 GTF](https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_mouse/release_M25/gencode.vM25.annotation.gtf.gz) · [45S sequences and provenance](resources/rrna/README.md)
3. Run the commands below from the installation root. Doctor prepares P3CB, U3CB and the DD-MET3 barcode pairing table from a pinned SeekSoulMethyl revision and verifies SHA256. The separate atlas step prepares the offline Census model, gene mapping, embedding and ontology for human annotation.
4. On HPC, validate and transfer sealed reference files first, then prepare dependencies and atlas data on the login node. Run the full Doctor from a terminal in the existing Jupyter allocation. It checks the six protocol/species DAGs, resource identities, and paired Alopex resources when available. Use `DNA_PIPELINE_ROOT` for a non-sibling Alopex installation.

```bash
bash core/doctor.sh conda
bash core/doctor.sh atlas
bash core/doctor.sh
```

Check existing resources with `bash core/doctor.sh conda --check`, `bash core/doctor.sh calling --check` or `bash core/doctor.sh atlas --check`. Run `bash core/doctor.sh test` for configuration, runtime and DAG checks.

On Apple Silicon, if Atlas reports conflicting OpenMP libraries, run `bash core/doctor.sh conda` and restart the Notebook kernel. The managed Atlas build uses a shared Conda OpenMP runtime for PyTorch and scikit-learn.

## Configure and import

```bash
mkdir -p /path/to/RNA_Project
cd /path/to/RNA_Project
/path/to/Lemmus/core/run_pipeline.sh --init-project
```

Edit the generated `00_config/config.yaml`. It contains shared paths and Slurm settings plus three modules, `cabernet`, `DD-MET3` and `DD-MET5`. For a human DD-MET3 project, edit these values in the existing template and keep the other modules.

```yaml
pipeline_mode: DD-MET3
DD-MET3:
  RNA:
    reference: hg38
    cores: 16
    mem_mb: 49152
    runtime: 720
```

`RNA.reference` selects `hg38` or `mm10`. `RNA.cores` sets the local CPU budget. Optional `RNA.quant_threads` ranges from 2 to that budget. `mem_mb` is in MiB and `runtime` is in minutes. The DD preprocessing rule requests 8,192 MiB. Published DD geometry, adapter order, orientation, quantification policy and DARLIN settings are fixed by the module. For an old DD-MET5 project, update `pipeline_mode: droplet` and its `droplet:` module to `DD-MET5` and add the DD-MET3 module from the template. Recompute with the selected protocol to publish chemistry-bound outputs.

Cabernet projects use `00_config/Barcode_Map.csv` with the RNA barcode, `PlateID` and `Cell_Order`. Check barcode lengths and one-to-one identities. Set `cabernet.DARLIN.enabled: false` for an RNA-only project. Optional DARLIN RNA rescue is configured under `cabernet.DARLIN`.

Put one paired FASTQ per raw RNA library under `01_raw/RNA/` and targeted DARLIN inputs under `01_raw/DARLIN/`. Use matching names such as `Blood_L001_R1_001.fastq.gz` and `Blood_L001_R2_001.fastq.gz`. Plain `_R1/_R2`, `_1/_2` and `.R1.raw/.R2.raw` are also accepted with gzip FASTQs. Use a distinct physical library identity for each pair. Then run `./run_pipeline.sh --refresh-manifest` and review `00_config/sample_manifest.tsv`. `sample_id` is the project library ID, `rna_sample` the raw basename, and `darlin_sample` the targeted basename when applicable. For DD projects, refresh records the selected `pipeline_mode` in each row’s `protocol` field. The launcher and downstream consumers check any declared chemistry against the project. Refresh preserves additional metadata and selected custom paths.

## Run and recover

```bash
./run_pipeline.sh --dry-run
./run_pipeline.sh
```

macOS uses the local executor. Linux/HPC uses Slurm, including when the launcher is started from a compute allocation. Check `04_logs/controller/` and the affected rule log for the first failure. Correct the input, environment or reference and rerun the same launcher with `02_work/` and `.snakemake/` retained. If the permit-list digest, orientation or calling provenance differs, run the producer with the current project settings. A failed or empty cell call leaves a diagnostic and blocks finalization.

If a downloaded DD resource fails SHA256 verification, move the named file out of `resources/droplet/`, run `bash core/doctor.sh calling` and verify with `bash core/doctor.sh calling --check`. If previously published joint results refer to another chemistry or pairing table, reopen the Notebook on the current RNA and DNA projects and regenerate their association.

## Outputs and joint QC

| Path | Contents |
| --- | --- |
| `03_results/count/<sample_id>/RNA.h5ad` | Final native gene counts. Gene IDs and symbols are retained. DD cell IDs are `<sample_id>_<RNA barcode>`, with an empty `PlateID`. |
| `02_work/rna_core/droplet_quant/<sample_id>/` | Native mapping, permit-list, quantification and biological background matrix before cell calling. |
| `02_work/droplet/<sample_id>/` | Preprocessing QC, all barcode calls and emptyDrops diagnostics. |
| `03_results/QC_Results/` | MultiQC report and data. Enabled Cabernet DARLIN additionally publishes `03_results/DARLIN/DARLIN_clone_id/DARLIN_Clone_ID.csv`. |
| `06_downstream/` | RNA QC, optional annotation and joint QC. |

For a DD project the Alopex delivery records its DNA design and tag source. Lemmus validates these when opening the sealed delivery. The 45S competitor count is recorded separately from the biological expression matrix. Final DD AnnData records the protocol, orientation, geometry, design and permit-list identities, preprocessing and calling evidence. Check the finalized matrix for each selected library and the nonempty MultiQC report before processing downstream results.

Run RNA QC using the managed atlas Python. Add `--analyze` for clustering and species-specific annotation. The RNA QC Notebook first shows a per-library comparison of cells before and after QC. The defaults require at least 1,000 counts and 300 supported genes per cell. MT percentage is diagnostic. Filtered cells retain raw counts and missing annotations. Restart Notebook kernels after a source update. [RNA QC Notebook](downstream/RNA_QC_Visualization.ipynb)

```bash
PIPELINE=/path/to/Lemmus
PYTHONPATH="$PIPELINE/core" "$PIPELINE/conda/current/atlas/bin/python" \
  -m lemmus.downstream.qc --project-dir /path/to/RNA_Project
```

For linked DNA, provide `--dna-project-root /path/to/DNA_Project` or open the [Droplet QC and doublet Notebook](downstream/RNA_Droplet_QC_Visualization.ipynb). Fill in both project roots. Alopex must have a complete DNA delivery, same-generation QC and the matrices used by the requested export. The sealed DNA `rna_sample` must match the raw RNA library. Both projects must have the same DD chemistry.

DD-MET3 has 248,832 one-to-one barcode pairs. Of their RNA barcodes, 82,944 are outside P3CB. Each modality calls cells with its own design. The pairing table is used only for association. The union ledger `DNA_RNA_cell_links.csv` retains `dna_barcode`, `rna_barcode`, native cell IDs, library links, missing mappings and missing QC. Joint QC includes cells with both results and permits an empty intersection. [Official pairing table](https://github.com/seekgene/SeekSoulMethyl/blob/v2.2.1/nf/bin/barcodes/DD-M_bUCB3_whitelist.csv)

The Notebook writes RNA Scrublet scores, joint QC and the shared RNA-singlet AnnData under `06_downstream/droplet_integration/`. Its DNA doublet step uses Alopex 1 Mb integer methylated/coverage counts. SingleCpG export preserves the original DNA cell axis and carries RNA QC and nullable doublet calls. Scrublet scores also depend on the RNA cell order. To reproduce them, use the same barcode order, random seed and threshold. To resume, use the same DNA delivery, RNA input and pairing-table identity.

Run the managed regression suite with `PYTHONPATH=core conda/current/rules/bin/python -m unittest discover -s tests -p 'test_*.py'`. The atlas and calling matrices cover their specialized dependencies.
