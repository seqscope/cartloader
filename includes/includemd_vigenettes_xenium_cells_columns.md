| Column | Meaning (10x definition) | Unit | Read by `run_together` |
|---|---|---|---|
| `cell_id` | Cell identifier: a text id such as `aaaagkdm-1` (prefix plus dataset suffix) in newer outputs, an integer in Xenium 1.0 outputs | | yes: joins centroids, outlines, clusters and transcripts |
| `x_centroid`, `y_centroid` | Cell centroid | µm | yes: cell points |
| `transcript_counts` | Molecules of gene features with Q-Score ≥ 20 | count | joint runs only (the per-sample `xeniumranger` import requires it) |
| `control_probe_counts` | Molecules of negative control probes | count | no |
| `genomic_control_counts` | Genomic control codewords (Xenium Prime only) | count | no |
| `control_codeword_counts` | Negative control codewords | count | no |
| `unassigned_codeword_counts` | Unassigned codewords | count | no |
| `deprecated_codeword_counts` | Deprecated codewords | count | no |
| `total_counts` | Sum of the transcript, control probe, control codeword, genomic control and unassigned codeword counts | count | no |
| `cell_area`, `nucleus_area` | Area of the cell and of its nucleus | µm² | no |
| `nucleus_count` | Number of detected nuclei | count | no |
| `segmentation_method` | How the cell was segmented | | no |

Older outputs have fewer columns (a Xenium 1.0 output has `cell_id`, `x_centroid`, `y_centroid`, `transcript_counts`, `control_probe_counts`, `control_codeword_counts`, `total_counts`, `cell_area`, `nucleus_area`); that is fine as long as the columns marked "yes" are there.
