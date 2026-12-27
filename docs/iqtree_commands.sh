#!/usr/bin/env bash
set -eu
cd "$(dirname "$0")/.."
mkdir reruns
iqtree3 -s data/original/01_alignment/Archaea_tRNA_Leu_Ser_Prim_QINSI.fasta -st DNA -m MFP -alrt 2000 -bb 2000 -asr -T AUTO --prefix reruns/Leu_Ser_Prim_unrooted -seed 421231
iqtree3 -s data/original/01_alignment/Archaea_tRNA_Leu_Ser_Prim_QINSI.fasta -st DNA -te data/original/06_prim_rooted_asr/Leu_Ser_Prim_97sites_Prim_rooted_named.treefile -m TIM+I+G4 -asr -T AUTO --prefix reruns/Leu_Ser_Prim_97sites_Prim_rooted_ASR -seed 675350
iqtree3 -s data/expanded/03_alignments/01_qinsi/Archaea_tRNA_Leu_Ser_Prim_expanded_QINSI.fasta -st DNA -m MFP -alrt 2000 -bb 2000 -asr -T AUTO --prefix reruns/Leu_Ser_Prim_expanded_94sites -seed 780751
iqtree3 -s data/expanded/03_alignments/01_qinsi/Archaea_tRNA_Leu_Ser_Prim_expanded_QINSI.fasta -st DNA -te data/expanded/05_prim_rooted_asr/Leu_Ser_Prim_expanded_94sites_PrimEdge_rooted_named.treefile -m GTR+F+I+G4 -asr -T AUTO --prefix reruns/Leu_Ser_Prim_expanded_94sites_PrimEdge_ASR -seed 332733
iqtree3 -s data/expanded/08_fixed_backbone_sensitivity/Archaea_tRNA_Leu_Ser_Prim_expanded_fixed97.fasta -st DNA -m MFP -alrt 2000 -bb 2000 -asr -T AUTO --prefix reruns/Leu_Ser_Prim_expanded_fixed97 -seed 101234
iqtree3 -s data/expanded/08_fixed_backbone_sensitivity/Archaea_tRNA_Leu_Ser_Prim_expanded_fixed97.fasta -st DNA -te data/expanded/08_fixed_backbone_sensitivity/Leu_Ser_Prim_expanded_fixed97_PrimEdge_rooted_named.treefile -m GTR+F+I+G4 -asr -T AUTO --prefix reruns/Leu_Ser_Prim_expanded_fixed97_PrimEdge_ASR -seed 517334
iqtree3 -s data/family/01_alignment/Leu_QINSI_aligned_DNA.fasta -st DNA -m MFP -alrt 2000 -bb 2000 -asr -T AUTO --prefix reruns/Leu_unrooted -seed 669541
iqtree3 -s data/family/01_alignment/Ser_QINSI_aligned_DNA.fasta -st DNA -m MFP -alrt 2000 -bb 2000 -asr -T AUTO --prefix reruns/Ser_unrooted -seed 629254
iqtree3 -s data/family/01_alignment/Leu_QINSI_aligned_DNA.fasta -st DNA -te data/family/03_prim_rooted/Leu_Prim_rooted_named_input.treefile -m K3Pu+I+R3 -asr -T AUTO --prefix reruns/Leu_Prim_rooted_named_ASR -seed 220335
iqtree3 -s data/family/01_alignment/Ser_QINSI_aligned_DNA.fasta -st DNA -te data/family/03_prim_rooted/Ser_Prim_rooted_named_input.treefile -m K3Pu+I+G4 -asr -T AUTO --prefix reruns/Ser_Prim_rooted_named_ASR -seed 587930
