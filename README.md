## Introduction

A bioinformatics pipeline that preprocesses single-cell RNA-seq data. It takes a samplesheet and CellRanger raw filtered count matrix as input, performs ambient RNA correction, doublet detection, sample aggregation, batch integration.

![nf-scrnaseq](docs/images/pipeline.png)

## Usage

> [!NOTE]
> If you are new to Nextflow and nf-core, please refer to [this page](https://nf-co.re/docs/usage/installation) on how to set-up Nextflow. Make sure to [test your setup](https://nf-co.re/docs/usage/introduction#how-to-run-a-pipeline) with `-profile test` before running the workflow on actual data.

First, prepare a samplesheet with your input data that looks as follows, where each row contains the sample name, a raw count HDF5 file and a filtered count HDF5 file from CellRanger, and whether demultiplexing is needed.

`samplesheet.csv`:
```csv
sample, raw_path, filtered_path, demultiplexing
CONTROL_REP1, raw_feature_bc_matrix.h5, filtered_feature_bc_matrix.h5, false
```
> [!Note]
> Optional columns `expected_droplets` and `empty_drop_training_fraction` for cellbender
> See suggestions on choice of the `expected_droplets` parameter [here](https://www.10xgenomics.com/analysis-guides/background-removal-guidance-for-single-cell-gene-expression-datasets-using-third-party-tools).

Next, prepare a parameter YAML file that looks as follows:

`params.yml`:
```yaml
samplesheet: "./samplesheet.csv"      # path to the sample sheet
outdir: "./out/"                      # directory containing the outputs
experiment:
    name: "experiment"                # experiment name for prefix
atac: false                           # whether the data is 10X Multiome data
aggregation: true                     # whether to aggregate samples
remove_doublets: false                # whether to remove cells marked as doublets
remove_outliers: false                # whether to remove cells markerd as outliers
scvi:                                 # scvi parameters (see bin/scvi_norm.py)
    n_latent: 50
    n_top_genes: 1000                 # Note: large values might give error in writing h5ad
postprocessing:                       # Postprocessing parameters (see bin/postprocessing.py)
   n_pca_components: 100
   n_diffmap_components: 20
   metadata: "./metadata.csv"         # path to metadata variables (optional)
celltypist:
    model: "Human_Lung_Atlas.pkl"     # model to use for celltypist
report:
   plot: "./markers.csv"              # custom variables to plot (optional)
seacells:                             # SEACells parameters (see bin/run_SEACells.py)
    n_SEACells: 25
    build_kernel_on: "X_pca"
    n_waypoint_eigs: 10
mount: "/home,/data1"                 # path to mount for singularity
with_gpu: true                        # using GPU
maxForks: 2                           # maximum number of processes in parallel (e.g # of GPU)
max_memory: "6.GB"                    # memory information
max_time: "6.h"                       # wall time information
max_cpus: 6                           # cpu information
```

Now, you can run the pipeline. For local run on HPC with singularity installed, execute the following command

```bash
nextflow run ./main.nf \
   -profile singularity \
   -params-file ./params.yml \
   -w ./work/
```

If you are using MSKCC lilac, you can use the pre-defined `lilac` profile that uses the LSF executor.
```bash
nextflow run ./main.nf \
   -profile lilac \
   -params-file ./params.yml \
   -w ./work/
```

## Changes on the `multiome-fix` branch

Based on joechanlab/nf-scrnaseq `7cb29bc`. These changes support running 10x Multiome samples one at a time before
[nf-Multiome_ATAC](https://github.com/carolanqiwu/nf-Multiome_ATAC/tree/multiome-fix).

| Change | Why | Where |
|---|---|---|
| Keep gene positions (`interval`) in `<name>_raw_RNA.h5` and `<name>_filtered_RNA.h5` | The field was dropped, so `ATAC_PEAK2GENE` in nf-Multiome_ATAC failed with `'names' attribute [3] must be the same length as the vector [0]` | `bin/extract_rna.py` |
| Pass `empty_drop_training_fraction` through `EXTRACT_RNA` | The workflow and `CELLBENDER` use six values per sample, but `EXTRACT_RNA` declared only five, so they did not match when `atac: true` | `modules/extract_rna/main.nf` |
| New `scvi.skip` parameter (default `false`) | A single-sample run needs no batch correction | `main.nf`, `modules/postprocessing/main.nf`, `nextflow.config` |
| `conf/iris_cpu.config` | Packages in `~/.local` leaked into the container and broke `EXTRACT_RNA` (`No module named 'yaml'`); it also uses the `cpu` and `gpu` partitions | use with `-c conf/iris_cpu.config` |

With `scvi.skip: true`, postprocessing uses the SCRAN output directly. CellTypist and the report are skipped too, because
they need the scVI output.

For an example, see [`conf/params_multiome_example.yml`](conf/params_multiome_example.yml).

### Final per-sample filter

Set `final_filter: true` to filter each sample after SCRAN, before PCA, clustering and SEACells. It removes cells with
fewer than 200 genes, flagged doublets, and cells whose % mito is above both the sample median + 2.5 MAD and 8%, then genes
seen in fewer than 3 remaining cells. The result is `<outdir>/<name>_final.h5ad`, with raw counts in `layers["counts"]`;
cell numbers are in `rna_final_filter/`. Cutoffs are the `final_filter_*` parameters in `nextflow.config`. It needs
`aggregation.enable: false`.

To apply it to samples that were already processed, add `--scran_dir <outdir>/rna_scran`. The run then starts from the
saved SCRAN output and skips all earlier steps, including CellBender.

> [!IMPORTANT]
> RNA `.h5` files made before this fix have no `interval` field. `-resume` may not notice the change to
> `bin/extract_rna.py` and can reuse the old files. Either rerun without `-resume`, or keep the old outputs and set
> `peak2gene_rna_h5` in nf-Multiome_ATAC.
