# rDsr cluster identification

`code_rdsr_clusterfind.py` groups hits within the same genome and contig using `gap = 10` (the maximum difference between consecutive hit gene indices). A cluster is retained if it contains either:

1. Both `dsrA` and `dsrB`; or
2. At least one of `dsrA/dsrB` and at least one of `dsrE/dsrF/dsrH`.

The supplied dataset yields **641 candidate clusters in 619 genomes**. Outputs retain the original `01_rdsr_all.*` filenames. Both `operon.all.txt` and `operon.rdsrAB_dsrEFH.txt` contain all retained candidates; the latter is a legacy filename.

## Manual phylogenetic exclusion

Based on the researcher's phylogenetic assessment, candidates from the following four SZUA-79 genomes fall outside rDsr and should be removed during downstream manual curation:

- `GCA_004195025.1`
- `GCA_021813595.1`
- `GCA_021822485.1`
- `GCA_023489335.1`

Each genome contributes one candidate cluster containing `dsrB` and `dsrF`. Removing these four clusters leaves **637 clusters in 615 genomes**. This exclusion is based on phylogeny, not taxonomy alone, and is not performed by the script.
