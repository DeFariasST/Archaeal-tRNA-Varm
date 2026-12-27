# Archaeal type II tRNA V arms and the pre-coding to coding transition

Reproduction package for the Leu and Ser analyses. The main workflow starts with archived alignments, structural annotations, IQ-TREE state estimates and network distances. It runs offline after installation.

## Run on Linux

Use Python 3.12, Bash and GNU coreutils. Run from the repository root in a clean environment.

    python3 -m venv .venv
    source .venv/bin/activate
    python3 -m pip install -r requirements.txt
    bash reproduce.sh

For a shorter check, use `bash reproduce.sh --quick`. This skips the statistical replay. The full run recalculates 22 tables in a temporary directory and compares them with the archived versions. The scripts regenerate files in results and network/results. The numeric checks use hashes or comparisons with tolerances. Font rendering can vary, so the PNG is excluded from hash checks. Keep Python assertions enabled.

## Find a result

| Manuscript | Files | Check |
|---|---|---|
| Sampling and alignment | [S1](results/S1.tsv), [inputs](data/inputs), [expanded QC](data/expanded/02_sequences) | 138 headers, original 84 retained, one fixed-backbone deletion |
| 3.3.1 | [Joint ASR](data/expanded/06_joint_asr_analysis), [family analyses](data/family) | Modal changes, branch endpoints and posterior filters |
| Table 1 and 3.3.2–3 | [Reported](docs/table1_reported.tsv), [recomputed comparisons](results/comparisons.tsv), [exclusion check](results/exclude_shortened.tsv) | All eight printed rows and three alignment designs |
| Lineage analyses | [PERMANOVA and Mantel](data/expanded/09_manuscript_revision/10_lineage_v_concordance/results) | 9,999 permutations |
| Figure 9 | [Counts](results/lengths.tsv), [rendering](results/figure9.png) | Recounted by node |
| Network | [Session](network/README.md), [graph inputs](data/graph) | 52,222 edges, including 46 between families |
| Table 2 | [Selected motifs](results/motifs.tsv), [matching records](results/motif_records.tsv) | Partial replication, discrepancies documented below |

Read [Methods and limitations](docs/methods.md) before interpreting alignment effects. [Provenance](data/provenance.tsv) records original and distributed hashes for curated analysis files. Machine paths and host identifiers were normalized. Historical scripts under data preserve project-specific assumptions. Use reproduce.sh for the portable workflow.

## Scope

The repository does not reproduce genome retrieval, tRNAscan-SE predictions, original manual cluster selection, molecular graphics or evolutionary cartoons. Some upstream identifiers and structural classification rules require confirmation. No public license has been selected. Confirm redistribution terms, author metadata and release version before publication.
