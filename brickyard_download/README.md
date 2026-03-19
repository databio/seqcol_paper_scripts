# brickyard_download

Looper pipelines that download reference genome FASTA files from various providers and compute GA4GH sequence collection digests. For each genome, the pipeline downloads the FASTA to the brickyard, computes its refget sequence collection digest, and reports the result to PEPhub via pipestat.

## Contents

- `metadata/` — PEP sample tables listing genomes to download (one CSV per provider/species combo) and PEP config files
- `pipeline/` — Pipeline scripts called by looper (download + digest computation)
- `.looper*.yaml` — Looper run configurations (one per provider/species combo)

## Looper configs

| Config | Description |
|---|---|
| `.looper.yaml` | Main human genome set (NCBI, UCSC, Ensembl, etc.) |
| `.looper_mm.yaml` | Main mouse genome set |
| `.looper_ncbi_38.yaml` | NCBI GRCh38 patch releases only |
| `.looper_ensembl.yaml` | Ensembl hg38 samples only |
| `.looper_ena.yaml` | ENA human genomes (different download method) |
| `.looper_ena_mm.yaml` | ENA mouse genomes |
| `.looper_local.yaml` | Human genomes manually downloaded (processed locally) |
| `.looper_local_mm.yaml` | Mouse genomes manually downloaded |

## Running

```bash
source .env
module load miniforge/24.3.0-py3.11
phc login
looper run -c .looper.yaml --package slurm --compute PARTITION=standard time='01-00:00:00' cores='16' mem='16000' -d
```
