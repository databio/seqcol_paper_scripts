# pephub_results_archive

Archived CSV exports of pipeline results from PEPhub. These are backups of results that were reported to PEPhub via pipestat during pipeline execution. Archived here for reproducibility and Zenodo deposit.

## digest_mapping/

Sequence collection digests computed for each downloaded FASTA. One file per species/subset.

| Column | Description |
|---|---|
| `sample_name` | Genome assembly identifier |
| `top_level_digest` | GA4GH refget sequence collection digest (level 1) |
| `brickyard_location` | Path to FASTA file on disk |
| `original_file_name` | Original filename as downloaded |
| `authority` | Genome provider |
| `brickyard_json_path` | Path to sequence collection JSON representation |
| `brickyard_chrom_sizes_path` | Path to derived chrom.sizes file |

## analysis_results/

Pairwise sequence collection comparisons. Each row compares two genomes across multiple attributes.

| Column | Description |
|---|---|
| `sample_name` | Comparison identifier |
| `digest1`, `digest2` | Sequence collection digests of the two genomes |
| `sample_name_1`, `sample_name_2` | Names of the two genomes |
| `jaccard_names` | Jaccard similarity of sequence names |
| `jaccard_lengths` | Jaccard similarity of sequence lengths |
| `jaccard_sequences` | Jaccard similarity of sequences |
| `jaccard_name_len` | Jaccard similarity of name-length pairs |
| `opa_*`, `opb_*` | Overlap proportions (A in B, B in A) for each attribute |
