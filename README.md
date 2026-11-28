# 5-HTR expression in FB neurons and key projection neurons that arborize in it

*This analysis was done by Claude with oversight by Shivan.*

## Connectome (Drosophila hemibrain v1.2.1)

Analysis in R with `neuprintr`; notebooks are in `connectome/Rmd/`, figures in `connectome/figures/readme/`, tables in `connectome/data/`.
Neurons are plotted from the hemibrain side that has more fan-shaped body (FB) intrinsic cells (printed by each notebook). Synapse counts are neuPrint per-partner postsynaptic-site counts restricted to the FB, with no normalisation.

### FB-intrinsic neurons

FB-intrinsic neurons have their arbors inside the fan-shaped body and are named by layer and type (for example FB6C). The figure shows the FB outline with one representative FB-intrinsic cell for each of layers 1 to 9 (the most numerous type in the layer, and its largest cell), each layer in its own shade of green (cells plotted: `connectome/data/fb_intrinsic_cells_plotted.csv`). Type FB6A is treated separately as the 23E10 neurons.

![FB-intrinsic neuron types](connectome/figures/readme/fig01_FB_intrinsic_types.png)

### 23E10

23E10 is an FB-extrinsic neuron known to express 5-HT2B in its arbor in the dFB. <!-- TODO: layer of innervation is known, add later -->

Bright blue dots mark the presynaptic sites (outputs) of the 23E10 neurons in the FB.

![23E10 on the FB-intrinsic types](connectome/figures/readme/focus_23E10.png)

Outputs of 23E10 onto neuron types within the FB (top 30 types; full table in `connectome/data/hist_23E10_partners_FB.csv`):

![23E10 outputs by partner type](connectome/figures/readme/hist_23E10.png)

## 1. Serotonergic neurons that influence the FB

### Which serotonergic neurons reach the FB?

All hemibrain types with "5-HT" in their name, plus ExR3 (this filtering is known to miss several 5-HT neurons including DPM), with their synapse counts in the FB (`connectome/Rmd/03_serotonergic_check_20261125.Rmd`; per-cell table in `connectome/data/serotonergic_cells_FB_counts.csv`):

| Type | Cells | Cells with FB outputs | FB output sites | FB input sites |
|---|---|---|---|---|
| ExR3 | 2 | 2 | 3421 | 7293 |
| 5-HTPLP01 | 1 | 0 | 0 | 0 |
| 5-HTPMPD01 | 2 | 0 | 0 | 0 |
| 5-HTPMPV01 | 2 | 0 | 0 | 0 |
| 5-HTPMPV03 | 2 | 0 | 0 | 0 |

ExR3 is the only serotonergic type identified in this method with synapses in the FB. Some other serotonergic neurons, including PLP, may influence the FB humorally during times of elevated overall 5-HT.

### 1.1 ExR3

ExR3 arborizes in the dFB, where FB6C (FB-intrinsic) and 23E10 (FB-extrinsic) also arborize. Each figure shows one ExR3 neuron (purple) over the FB-intrinsic types, with its presynaptic sites in the FB as black dots.

![ExR3 left](connectome/figures/readme/focus_ExR3_L.png)
![ExR3 right](connectome/figures/readme/focus_ExR3_R.png)

Outputs of each ExR3 neuron onto neuron types within the FB:

![ExR3 left outputs by partner type](connectome/figures/readme/hist_ExR3_L.png)

### 1.2 PLP

5-HTPLP01 (PLP) arborizes adjacent to the FB and may provide serotonergic tone during elevated overall 5-HT output, but does not arborize within it. Black dots mark all of its presynaptic sites; none lie in the FB.

![5-HTPLP01](connectome/figures/readme/focus_PLP_R.png)

## Part 2: single-cell expression of 5-HT receptors in R23E10-labelled and other fly brain cells

Reanalysis of the single-cell RNA-seq data of Sarnataro et al., *Mitochondrial origins of the pressure to sleep*, Nature 645 (2025), https://doi.org/10.1038/s41586-025-09261-y. The aim is to ask which 5-HT receptors are expressed in the R23E10 (23E10) neurons, the dorsal fan-shaped body neurons (dFBNs).

**Revision note.** An earlier version of this analysis picked the candidate cluster using which runs its cells came from and a looser VGlut filter. It gave a different cluster, in which 5-HT2A was enriched and 5-HT2B was not. This version follows the paper's own definition of the dFBNs (below), and the result now agrees with the paper: 5-HT2B is enriched. Tables and figures are in `scrna/tables/papermatch/` and `scrna/figures/papermatch/`; the script is `scrna/papermatch_20261127.R`.

### Data

- **GEO accession:** GSE256379 (12 SRA runs, SRR28053839 to SRR28053850).
- **Design (paper):** R23E10-GAL4 driving UAS-6xEGFP; female brains dissociated and sorted by FACS into an EGFP-positive fraction and the EGFP-negative flow-through; 10x Chromium v3/v3.1; NovaSeq 6000; rested versus sleep-deprived; three biological replicates.
- **Runs used (10 of 12):**

| SRA run | GEO sample | FACS fraction | Condition | Batch* | STARsolo filtered barcodes | Unique-mapping reads | Cells after QC | dFB cluster cells |
|---|---|---|---|---|---|---|---|---|
| SRR28053840 | GSM8096444 | EGFP+ | Sleep-deprived | C | 106 | 44% | 86 | 1 |
| SRR28053842 | GSM8096442 | EGFP+ | Rested | C | 123 | 56% | 109 | 4 |
| SRR28053843 | GSM8096441 | EGFP- | Sleep-deprived | B | 510 | 44% | 83 | 0 |
| SRR28053844 | GSM8096440 | EGFP+ | Sleep-deprived | B | 232 | 66% | 118 | 9 |
| SRR28053845 | GSM8096439 | EGFP- | Rested | B | 7,892 | 91% | 7,467 | 0 |
| SRR28053846 | GSM8096438 | EGFP+ | Rested | B | 1,107 | 87% | 585 | 53 |
| SRR28053847 | GSM8096437 | EGFP- | Sleep-deprived | A | 2,845 | 88% | 2,511 | 0 |
| SRR28053848 | GSM8096436 | EGFP+ | Sleep-deprived | A | 446 | 91% | 331 | 37 |
| SRR28053849 | GSM8096435 | EGFP- | Rested | A | 2,003 | 78% | 2 | 0 |
| SRR28053850 | GSM8096434 | EGFP+ | Rested | A | 172 | 90% | 93 | 9 |

\*Batch letters are inferred from run order (the run-to-sample map is in `metadata/sample_map.csv`); they are not given in GEO.

**Excluded runs.** SRR28053839 and SRR28053841 (the large EGFP-negative flow-through runs of replicate 3) were excluded. Replicate 3 was sequenced with a different read structure: four files (two 151 bp reads and two 10 bp index reads) instead of the three of the other runs (28 bp barcode+UMI, 98 bp cDNA, 8 bp index). We could align the two EGFP-positive runs of that replicate (SRR28053840 and SRR28053842) after identifying the barcode read by its poly-T stretch and trimming the cDNA read to 98 bp, but they map poorly (44% and 56% unique reads), and the two large EGFP-negative runs (22 to 25 GB each) failed at barcode-file detection. There is likely a simple fix for this, but I thought we had enough replicates for the scope of the question asked. To not waste time unless necessary, we proceeded without these replicates. Their reads are still on disk and could be added later. The EGFP-negative fraction is therefore represented by four runs, not six; after QC, run SRR28053849 keeps only 2 cells, so in practice it rests on SRR28053845 and SRR28053847 (plus 83 cells from SRR28053843).

### Alignment

Reads were aligned with **STARsolo** (STAR 2.7.11b), not Cell Ranger, because Cell Ranger is Linux-only and this analysis was run on a Mac laptop. The paper used a Drop-seq-style script with STAR 2.6.1b. Settings: `--soloType CB_UMI_Simple` (16 bp cell barcode, 12 bp UMI), no barcode whitelist, `--soloFeatures Gene`, `--soloCellFilter EmptyDrops_CR`, no BAM output. For the four-file runs the cDNA read was trimmed with `--clip3pNbases 53` to 98 bp. Pipeline scripts are in `scripts/`.

### Reference genome and transgene contig

- **Genome:** FlyBase *D. melanogaster* release r6.22 (FB2018_03), FASTA and GTF, matching the genome release used in the paper (BDGP6.22).
- **Transgene contig (`EGFP_p10`, 1,431 bp):** the paper aligned to the GAL4 and EGFP-p10 3'UTR transgene sequences, but the exact UAS-6xEGFP sequence is not available from FlyBase or the paper (the reporter was built by Gateway cloning into a p10 3'UTR vector). We therefore built a stand-in contig from standard parts: (1) the EGFP coding sequence, 720 bp, from pEGFP-N1 (GenBank U55762, CDS 679 to 1398); followed by (2) the 711 bp region downstream of GFP in Addgene plasmid 36431 (pJFRC28), positions 7824 to 8534, which holds the 666 bp p10 3'UTR plus a few flanking bases. The pJFRC plasmids carry Drosophila-codon-optimized GFP, so only their p10 region was used. The p10 UTR is not annotated in the Addgene file, so these boundaries are an estimate.
- **Annotation:** the whole contig (positions 1 to 1,431) is annotated as a single exon, so reads anywhere in EGFP or the p10 3'UTR are counted as EGFP. 10x 3' reads are expected to come from the p10 3'UTR end.
- **Not done:** we did not write alignments (no BAM), so we have not looked at how reads align to the transgene contig; this could be done. The contig is a stand-in for the real 6xEGFP construct, and EGFP reads are found in only 10 to 38% of cells from the EGFP-positive runs (0 to 6% in the EGFP-negative runs), so GFP mapping is probably not great. For comparison, the paper does not report a GFP mapping rate (in the Methods text we could read). It aligned reads with STAR 2.6.1b to a reference with the GAL4 and EGFP-p10 3'UTR transgene sequences added, and it nominated R23E10 neurons as cells with elav, nSyb, AstA-R1 and EGFP all above 2 on the log-normalized scale (the EGFP cutoff bisects a bimodal distribution, Extended Data Fig. 1e). Those cells were mapped onto re-clustered glutamatergic cells, and the dFBNs are the distinct cluster they fall in (323 cells), so the cluster, not the per-cell gate, is the final definition, as here. The paper re-clustered with 150 variable features; we used 30 PCs at resolution 0.5, which could change the cluster membership. The GAL4 contig was omitted here, although the paper included it as another transgene in the alignment. GFP is the marker of importance.

### Clustering all cells (Seurat)

Seurat v5, following the paper's settings: 800 to 10,000 UMIs and 200 to 5,000 genes per cell; genes detected in fewer than 3 cells removed (the 5-HT and octopamine receptors, the paper's dFB marker genes and EGFP were kept so they can be plotted); log-normalisation (scale factor 10,000); 10,000 variable features; replicate batch regressed; 50 principal components; shared-nearest-neighbour clustering at resolution 0.2; UMAP on 50 dimensions. No mitochondrial filter is applied, because the paper's Methods give none, though it is likely a standard cutoff of \_\_\_ was used. I don't think it's likely that refraining from implementing this would change the results of this analysis, but this is noted. This gives 11,385 cells in 27 clusters (0 to 26). About 11.6% of the cells come from EGFP-positive runs.

<p><img src="scrna/figures/papermatch/umap_clusters.png" width="32%"> <img src="scrna/figures/papermatch/umap_EGFP_positive_runs.png" width="32%"> <img src="scrna/figures/papermatch/umap_condition.png" width="32%"></p>
<p><img src="scrna/figures/papermatch/umap_batch.png" width="32%"> <img src="scrna/figures/papermatch/umap_EGFP_expression.png" width="32%"> <img src="scrna/figures/papermatch/umap_UMIs_per_cell.png" width="32%"></p>

*Top row: clusters; cells from EGFP-positive runs; rested versus sleep-deprived. Bottom row: replicate batch; EGFP transgene expression; UMIs per cell.*

Top 3 marker genes per cluster:

<img src="scrna/figures/papermatch/dotplot_top_markers_per_cluster.png" width="100%">

### 5-HT receptor expression in all clusters

<img src="scrna/figures/papermatch/dotplot_5HT_receptors_all_clusters.png" width="45%">

The clusters are not named yet, and most of them are driven by the EGFP-negative population, which makes up about 88% of the cells and is brain-wide. The 5-HTR expression above is not useful without naming clusters.

### Finding the dFB neurons

The paper identified neurons nominated by R23E10-GAL4 by the expression of elav and nSyb, AstA-R1 (the gene whose enhancer is the R23E10 fragment) and EGFP, with expression cutoffs on the log-normalised scale chosen to bisect bimodal distributions (EGFP and VGlut above 2). It then re-clustered the glutamatergic (VGlut-expressing) neurons, in which the dFBNs form a distinct cluster of 323 cells (237 rested, 86 sleep-deprived). It used 150 variable features for the re-clustering. Its Fig. 1b names crossveinless-c, Dop1R2, 5-HT2B and AstA as dFBN markers.

We did the same:

1. Neurons: cells with elav and nSyb detected.
2. Glutamatergic neurons: VGlut above 2, which gives 2,286 cells.
3. R23E10 neurons: neurons with AstA-R1 detected and EGFP above 2, which gives 147 cells (261 if the EGFP cutoff is relaxed to above 0). Our stand-in EGFP contig detects the transgene less well than the paper's, so this rule is stricter in practice.
4. Re-cluster the glutamatergic neurons with 150 variable features, 30 principal components and resolution 0.2 (the only resolution the paper states). The dFB cluster is the sub-cluster holding the most R23E10 neurons: sub-cluster 5, with 113 cells, 85 of them R23E10 neurons (75%). Run membership and 5-HT2B are not used.

The cluster is stable: it has the same 113 cells at resolutions 0.2, 0.3 and 0.5, and at 0.8 and 1.0 it narrows to 71 cells, 62 of them R23E10 neurons (87%).

<img src="scrna/figures/papermatch/hist_cutoffs_VGlut_EGFP.png" width="60%">

<p><img src="scrna/figures/papermatch/umap_glutamatergic_subclusters.png" width="40%"> <img src="scrna/figures/papermatch/umap_glutamatergic_R23E10_neurons.png" width="40%"></p>

<img src="scrna/figures/papermatch/dotplot_paper_dFBN_markers_glutamatergic_subclusters_boxed.png" width="55%">

*Top left: VGlut-positive neurons re-clustered. Top right: R23E10 neurons (orange) among them. Below: the paper's dFBN markers, plus AstA-R1, CG44153, Eip93F and EGFP, across the sub-clusters; red boxes mark sub-clusters 5 (the dFB cluster used below) and 2.*

Percent of cells with each gene detected, dFB cluster against all other cells:

| Gene | dFB cluster | All other cells |
|---|---|---|
| AstA-R1 | 87.6% | 13.1% |
| CG44153 | 97.3% | 28.5% |
| Eip93F | 68.1% | 41.5% |
| EGFP | 94.7% | 6.2% |
| 5-HT2B | 38.9% | 3.5% |
| AstA | 13.3% | 1.1% |
| Dop1R2 | 23.0% | 16.8% |
| cv-c (crossveinless-c) | 0.0% | 3.9% |

The EGFP and AstA-R1 values are partly built in, since those genes were used to pick the cluster. 5-HT2B was not used to pick our cluster; we tested it afterwards. The paper, however, lists 5-HT2B among the known markers that define its own dFBN cluster (Fig. 1b; it is a known dFBN receptor, Qian et al. 2017). So 5-HT2B enrichment here is a positive control that our cluster matches the paper's, not a new finding. The new information is the other receptors (5-HT7 enriched; 5-HT2A, 5-HT1A and 5-HT1B not). AstA is in a subset of the cluster, as the paper describes. cv-c is not detected, and Dop1R2 is only weakly higher; see the flags.

In the all-cell clustering the 113 dFB cells fall in two clusters: 66 in cluster 19 and 47 in cluster 1. Those two numbers match the split by condition exactly (66 rested, 47 sleep-deprived), which may reflect the sleep-deprivation transcriptional response the paper describes. We have not tested this.

<p><img src="scrna/figures/papermatch/umap_dFBN_highlight.png" width="32%"> <img src="scrna/figures/papermatch/umap_R23E10_neurons_all_cells.png" width="32%"></p>

*Left: the dFB cluster on the all-cell UMAP. Right: R23E10 neurons by the rule above.*

### 5-HT receptor enrichment in the dFB neurons

<img src="scrna/figures/papermatch/dotplot_5HT_octopamine_dFBN_vs_other.png" width="60%">

*5-HT receptors, with octopamine receptors as a reference set, in the dFB cluster versus all other cells. Colour is scaled average expression across the two groups.*

Wilcoxon rank-sum tests, dFB cluster against all other cells (`scrna/tables/papermatch/receptor_DE_dFBN.csv`). Adjusted p-values are Bonferroni-corrected over the 11 receptors tested, not the whole genome, and p = 0 means below the numerical limit:

| Receptor | dFB cluster | All other cells | log2 fold change | Adjusted p |
|---|---|---|---|---|
| 5-HT2B | 38.9% | 3.5% | +2.77 | 0 |
| 5-HT7 | 56.6% | 15.2% | +1.28 | 0 |
| 5-HT2A | 2.7% | 16.0% | -3.69 | 0.98 |
| 5-HT1A | 0.9% | 23.7% | -5.37 | 0.00017 |
| 5-HT1B | 2.7% | 15.0% | -2.65 | 1 |

5-HT2B and 5-HT7 are enriched, and 5-HT2A, 5-HT1A and 5-HT1B are not. The same pattern holds against other VGlut-positive cells only (5-HT2B +2.85, 5-HT7 +1.42, 5-HT2A -4.48 with adjusted p = 0.007). Among the octopamine reference receptors, Octbeta3R is higher (+0.82) and Octbeta2R lower (-2.44) in the dFB cluster, and the rest are not significant.

### Notes: how far to trust this

<p><img src="scrna/figures/papermatch/qc_dFBN_cells_per_run.png" width="32%"> <img src="scrna/figures/papermatch/qc_UMIs_per_cell_by_run.png" width="32%"> <img src="scrna/figures/papermatch/qc_EGFP_detection_by_run.png" width="32%"></p>

- The dFB cluster comes mostly from two runs: 53 of 113 cells from SRR28053846 (rested) and 37 from SRR28053848 (sleep-deprived), with 9 each from SRR28053844 (sleep-deprived) and SRR28053850 (rested), 4 from SRR28053842 and 1 from SRR28053840. It has 66 rested and 47 sleep-deprived cells, against 237 and 86 in the paper. The paper's cluster is about three times larger, which fits the two excluded runs and our stricter EGFP rule. The paper does not say which libraries its cells come from.
- Cells from the EGFP-positive runs are 11.6% of all cells, and the dFB cluster is 8.5% of the cells in those runs.
- EGFP reads are found in 10 to 38% of cells in the EGFP-positive runs overall (0 to 6% in EGFP-negative runs) and in 95% of the dFB cluster; the transgene contig is a stand-in (see above).
- Runs SRR28053840, 842, 843 and 844 have poor mapping (44 to 66% unique reads). Many barcodes in runs 843, 846 and 849 fall below the 800-UMI filter (849 keeps 2 of 2,003).

### Future work: if a sound rationale emerges, the analysis can be continued

- Name the clusters using published fly brain atlas markers.
- Check glutamatergic sub-cluster 2, which is also high for cv-c, Dop1R2, AstA-R1, EGFP and Eip93F (see the marker dotplot), to see whether it is part of the dFBN population, and what its 5-HT receptor profile is.
- Add the two large EGFP-negative replicate-3 runs (SRR28053839 and SRR28053841), which would need a pipeline fix for their read layout.
- Inspect the alignments to the `EGFP_p10` contig and test a different transgene reference; add the GAL4 contig.
- Compare rested and sleep-deprived dFB neurons (66 versus 47 cells), with batch as a covariate.

### Flags: differences from the paper and open checks

Checked against the full text of Sarnataro et al. (Methods, Fig. 1, Extended Data Fig. 1).

- **cv-c is not detected in the dFB cluster** (0%, against 3.9% elsewhere), though the paper lists crossveinless-c as a dFBN marker. The gene symbol may not match our annotation (FlyBase r6.22), or the gene may be too lowly expressed; not yet checked.
- **Dop1R2 is only weakly higher** in the dFB cluster (23% against 17%), though the paper lists it as a marker.
- **EGFP rule:** the paper's Methods say R23E10 neurons expressed elav and nSyb plus AstA-R1 and EGFP "at a level >2", and list the cutoffs for VAChT, VGlut, Gad1 and EGFP as chosen to bisect bimodal distributions. We applied the cutoff of 2 to VGlut and EGFP only, and required elav, nSyb and AstA-R1 to be detected. There are likely further details about the authors' filtering that we were not able to recapitulate using the details explicit in the manuscript.
- **Cell counts:** the paper has 13,173 high-quality cells and 323 dFB neurons; we have 11,385 and 113, with two of twelve runs missing.
- **Software and cell calling:** the paper used Seurat 4.1 and STAR 2.6.1b, and kept barcodes up to the shoulder of the cumulative read curve. We used Seurat 5, STAR 2.7.11b and STARsolo EmptyDrops_CR, then the UMI and gene filters. Clusters can differ because of this.
- **Re-clustering choices not given by the paper:** the number of principal components (we used 30) and the resolution (we used 0.2, the paper's resolution for the all-cell clustering).
- **Per-run data:** the paper merged three replicates and gives no per-run or per-library cell counts.
- **Low-quality runs:** SRR28053849 keeps 2 cells after QC, so the rested EGFP-negative fraction rests on SRR28053845 alone.
- **GABAergic cells:** the paper notes a pair of GABAergic R23E10 cells that project to the suboesophageal ganglion. A VGlut-based selection excludes them by design.
- **Code availability:** the authors' Code availability statement points only to the generic Broad Drop-seq Alignment Cookbook on GitHub (https://github.com/broadinstitute/Drop-seq) and the Seurat website. It does not link a repository with their own analysis scripts, so their exact filtering and clustering steps cannot be checked.
- **Sub-cluster 2:** in the marker dotplot, glutamatergic sub-cluster 2 is also high for cv-c, Dop1R2, AstA-R1, EGFP and Eip93F, but we picked sub-cluster 5 because it holds the most R23E10 neurons. The paper's dFBN cluster may correspond to 5, 2 or both; sub-cluster 2 has not been examined.
- **Batch letters:** A, B and C are inferred from run order and may not match the paper's three replicates.
- **Condition split:** the dFB cells fall in two all-cell clusters whose sizes match the rested and sleep-deprived counts exactly; this has not been tested.
