# Hippocampal subfield segmentation — QC record

**Pipeline.** fast-ashs (ASHS) v2.0.0, atlas **ASHS-PMC-T2** (`ashs_atlas_upennpmc_20210803`, older-adult T2 protocol). Inputs: highres T1w (`-g`) + highres T2w TSE (`-f`). Output used: `*_lfseg_corr_usegray` (joint-label fusion + corrective learning, gray-matter-constrained). Segmentations are in native T2 (TSE) space, 448×448×30. Run on NYU Torch (partition cs, 16 cores).

**QC method.** Each segmentation was checked for (i) pipeline completion and full label set, (ii) subfield volumes within normal adult range, (iii) left/right symmetry, and (iv) visual inspection of subfield topology on the T2 (anterior MTL cortex → mid-body CA/DG/SUB → posterior tail), shown in `ashs_subfields_qc.pdf`.

## Summary

| Subject | Status | Labels | Seg dims | ICV (cm³) | HC-subfield vol L / R (mm³) | L/R asymmetry | Visual QC |
|---|---|---|---|---|---|---|---|
| sub-110 | completed | 11/11 | 448×448×30 | 1230 | 2698 / 2519 | 6.9% | pass |
| sub-111 | completed | 11/11 | 448×448×30 | 1391 | 2502 / 2270 | 9.7% | pass |
| sub-112 | completed | 11/11 | 448×448×30 | 1246 | 2450 / 2534 | 3.4% | pass |

HC-subfield vol = CA1+CA2+CA3+DG+SUB (subiculum). Asymmetry = |L−R| / mean. All three within normal range (<10%); no missing labels; subfield topology correct on inspection.

## Per-subfield volumes (mm³, corr_usegray)

| Subject | Hemi | CA1 | CA2 | CA3 | DG | SUB | ERC | BA35 | BA36 | PHC |
|---|---|---|---|---|---|---|---|---|---|---|
| sub-110 | L | 1342 | 24 | 56 | 889 | 386 | 474 | 511 | 2274 | 946 |
| sub-110 | R | 1193 | 24 | 65 | 857 | 380 | 508 | 455 | 2188 | 986 |
| sub-111 | L | 1314 | 31 | 30 | 749 | 379 | 389 | 529 | 2458 | 813 |
| sub-111 | R | 1162 | 27 | 43 | 683 | 355 | 287 | 415 | 2070 | 948 |
| sub-112 | L | 1211 | 30 | 29 | 775 | 404 | 371 | 520 | 1612 | 931 |
| sub-112 | R | 1308 | 21 | 36 | 849 | 320 | 335 | 488 | 1704 | 912 |

*Labels: CA1–CA3 and DG = hippocampal subfields; SUB = subiculum; ERC = entorhinal cortex; BA35/BA36 = perirhinal cortex; PHC = parahippocampal cortex. Volumes in the CSV (`ashs_subfield_volumes.csv`) include ICV for normalization.*
