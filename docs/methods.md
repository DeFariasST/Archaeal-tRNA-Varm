# Methods and audit notes

## Samples and coordinates

The 10-species analysis includes 45 Leu and 37 Ser tRNAs plus two proposed Prim references. The expanded sample adds 30 Leu and 24 Ser records. Each family includes all sampled cognate tRNAs across species. Prim sequences represent model constructs. The V-arm network is a separate record collection.

S1 links each input sequence to both expanded alignments. For the original 82 biological records, header intervals were converted from zero-based half-open coordinates to one-based inclusive outer spans. Retain the original header for joined features. For the 54 added records, the bounds and strand come from the tRNAscan QC file. Assembly identifiers for these additions remain unverified. Chromosome accessions are available. No live database cross-check was performed. Five rejected candidates are documented in data/expanded/02_sequences/excluded_trnas.tsv.

## Alignment, trees and state reconstruction

The archived Q-INS-i alignments contain 97 columns for 84 records and 94 for 138 records. The fixed-backbone control retains all 84 original aligned rows. MAFFT --add --keeplength removed one nucleotide from Saccharolobus_islandicus|Ser|TGA|tRNA14. Its projection produced 22 base mismatches and one unprojected residue. The 94-column projection has zero mismatches.

The IQ-TREE 3.1.3 logs document ModelFinder and 2,000 replicates each for SH-aLRT and ultrafast bootstrap in the main searches. ASR used supplied topologies and model-derived reference rooting. IQ-TREE reports TIM+F+I+G4 for the original joint analysis, GTR+F+I+G4 for both expanded analyses, K3Pu+F+I+R3 for Leu and K3Pu+F+I+G4 for Ser. The original command lines sometimes omit the empirical-frequency suffix reported by IQ-TREE. The [optional command file](iqtree_commands.sh) uses recorded seeds, archived alignment and topology files, and a fresh reruns directory. Run once with Bash from a clean checkout if IQ-TREE 3.1.3 is available. The commands were checked for input paths and shell syntax. Tree search and ASR optimization were not repeated here.

The expanded 94-site modal comparison of PRIM_MRCA and MODERN_MRCA gives 16 differences. Fifteen pass the 0.80 posterior threshold at both nodes and eight map to the variable region. This descriptive count does not apply the Table 1 occupancy mask. The family branch tables have 340 Leu and 438 Ser changes. Matching endpoints and a posterior cutoff of 0.80 at both ends retain 242 and 271. The archived enrichment statistics were not refitted.

## Paired comparisons

With Prim occupancy at least 0.75, substitutions require Prim posterior at least 0.80 and a present modern nucleotide. Occupancy at most 0.25 defines absence. Intermediate positions are excluded from structural scoring. Structural divergence is the proportion of evaluable positions with an occupancy difference. Rates are averaged within species and family. The difference is Ser minus Leu. Two-sided exact sign flips enumerate 1,024 or 65,536 assignments. The scripts adjust informative tests within each alignment using Benjamini–Hochberg. They also compute sign tests. The fixed control uses the original consensus map.

Only five sites contribute to the V-arm substitution mask in each design. The original and fixed masks are columns 47 and 59–62, while the de novo mask uses 48–52. Column numbers belong to different alignments. Structural comparisons use 17 of 19 or 13 of 22 sites. The original and fixed estimates agree in direction, whereas the de novo substitution contrast reverses and neither de novo V-arm contrast passes FDR 0.05. Changes in coordinate assignment, reference inference and masks limit direct comparison.

The additional exclusion analysis removes the shortened record from the fixed-backbone rate table, recomputes within-species means and all paired tests, and retains the archived ASR and alignment. It is a post hoc statistical sensitivity check. Both V-arm effects persist. This does not resolve the disagreement with the de novo alignment.

## Lineage effects

The 94-column analysis uses V sites 48–69 and p-distances excluding double gaps. The archived code uses nine clade labels, 9,999 permutations and seed 20261022. Single-factor models permute labels. Conditional models permute the distance-derived matrix jointly by rows and columns. The quantity called partial_R2 in the script is the incremental term sum of squares divided by total sum of squares. The design does not restrict permutations by species or correct phylogenetic dependence. Treat results as exploratory associations. The replay checks PERMANOVA, Mantel and distance tables. It adapts input paths and replaces Bio.SeqIO with a lightweight reader for the supplied plain FASTAs in temporary copies.

## Network and motif checks

The archived workflow used MAFFT --auto, FastTree -nt and tree path distances rounded to six decimals. Applying the inclusive 0.15 threshold reproduces the original and Cytoscape edge lists exactly. Of 1,941 records, 54 lack qualifying neighbors. The connected-node sample comprises 1,071 Leu and 816 Ser records across 98 components. Endpoint order has no temporal interpretation. Component indices have no correspondence established with manual cluster labels.

Table 2 checks uppercase RNA sequences once per node. N matches one canonical base and .* allows an arbitrary internal segment. The Leu pattern UGGCGNNGGCCNNC gives 289 matches. Requiring only the two stem triplets in 14-mers gives 294, with five additional records carrying A at V5. The exact proposed cluster 1 sequence occurs 80 times. For Ser, the UGGGC prefix with GCCCAC and GCCCGC suffixes gives 25 and 50 versus 9 and 66 tabulated. The two changes cancel in the S1 total of 95. A discussion passage also gives 96. The S1-star screen gives 68. The S2 terminal rule gives 75 versus 68. Obtain original record assignments and structural criteria before changing Table 2. Sequence matches alone do not establish ancestry.
