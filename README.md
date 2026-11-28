# 5-HTR expression in FB neurons and key projection neurons that arborize in it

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

All hemibrain types with "5-HT" in their name, plus ExR3, with their synapse counts in the FB (`connectome/Rmd/03_serotonergic_check_20261125.Rmd`; per-cell table in `connectome/data/serotonergic_cells_FB_counts.csv`):

| Type | Cells | Cells with FB outputs | FB output sites | FB input sites |
|---|---|---|---|---|
| ExR3 | 2 | 2 | 3421 | 7293 |
| 5-HTPLP01 | 1 | 0 | 0 | 0 |
| 5-HTPMPD01 | 2 | 0 | 0 | 0 |
| 5-HTPMPV01 | 2 | 0 | 0 | 0 |
| 5-HTPMPV03 | 2 | 0 | 0 | 0 |

ExR3 is the only serotonergic type with synapses in the FB. The 5-HTPLP01 and 5-HTPM types have none, so they do not arborize within it.

### 1.1 ExR3

ExR3 arborizes in the dFB, where FB6C (FB-intrinsic) and 23E10 (FB-extrinsic) also arborize. Each figure shows one ExR3 neuron (purple) over the FB-intrinsic types, with its presynaptic sites in the FB as black dots.

![ExR3 left](connectome/figures/readme/focus_ExR3_L.png)
![ExR3 right](connectome/figures/readme/focus_ExR3_R.png)

Outputs of each ExR3 neuron onto neuron types within the FB:

![ExR3 left outputs by partner type](connectome/figures/readme/hist_ExR3_L.png)
![ExR3 right outputs by partner type](connectome/figures/readme/hist_ExR3_R.png)

### 1.2 PLP

5-HTPLP01 (PLP) arborizes adjacent to the FB and may provide serotonergic tone during elevated overall 5-HT output, but does not arborize within it. Black dots mark all of its presynaptic sites; none lie in the FB.

![5-HTPLP01](connectome/figures/readme/focus_PLP_R.png)

## Part 2: single-cell expression of 5-HT receptors in R23E10-labelled and other fly brain cells

Reanalysis of the single-cell RNA-seq data of Sarnataro et al., *Mitochondrial origins of the pressure to sleep*, Nature 645 (2025), https://doi.org/10.1038/s41586-025-09261-y. The aim is to ask which 5-HT receptors are expressed in the R23E10 (23E10) neurons. Status: in progress; the cell types are not yet named (see Future work).

### Data

- **GEO accession:** GSE256379 (12 SRA runs, SRR28053839 to SRR28053850).
- **Design (paper):** R23E10-GAL4 driving UAS-6xEGFP; female brains dissociated and sorted by FACS into an EGFP-positive fraction and the EGFP-negative flow-through; 10x Chromium v3/v3.1; NovaSeq 6000; rested versus sleep-deprived; three biological replicates.
- **Runs used (10 of 12):**

| SRA run | GEO sample | FACS fraction | Condition | Batch* | STARsolo filtered barcodes | Unique-mapping reads |
|---|---|---|---|---|---|---|
| SRR28053840 | GSM8096444 | EGFP+ | Sleep-deprived | C | 106 | 44% |
| SRR28053842 | GSM8096442 | EGFP+ | Rested | C | 123 | 56% |
| SRR28053843 | GSM8096441 | EGFP- | Sleep-deprived | B | 510 | 44% |
| SRR28053844 | GSM8096440 | EGFP+ | Sleep-deprived | B | 232 | 66% |
| SRR28053845 | GSM8096439 | EGFP- | Rested | B | 7,892 | 91% |
| SRR28053846 | GSM8096438 | EGFP+ | Rested | B | 1,107 | 87% |
| SRR28053847 | GSM8096437 | EGFP- | Sleep-deprived | A | 2,845 | 88% |
| SRR28053848 | GSM8096436 | EGFP+ | Sleep-deprived | A | 446 | 91% |
| SRR28053849 | GSM8096435 | EGFP- | Rested | A | 2,003 | 78% |
| SRR28053850 | GSM8096434 | EGFP+ | Rested | A | 172 | 90% |

\*Batch letters are inferred from run order (the run-to-sample map is in `metadata/sample_map.csv`); they are not given in GEO.

**Excluded runs.** SRR28053839 and SRR28053841 (the large EGFP-negative flow-through runs of replicate 3) were excluded. Replicate 3 was sequenced with a different read structure: four files (two 151 bp reads and two 10 bp index reads) instead of the three of the other runs (28 bp barcode+UMI, 98 bp cDNA, 8 bp index). We could align the two EGFP-positive runs of that replicate (SRR28053840 and SRR28053842) after identifying the barcode read by its poly-T stretch and trimming the cDNA read to 98 bp, but they map poorly (44% and 56% unique reads), and the two large EGFP-negative runs (22 to 25 GB each) failed at barcode-file detection. To proceed we left those two out. Their reads are still on disk and could be added later. The EGFP-negative fraction is therefore represented by four runs, not six.

### Alignment

Reads were aligned with **STARsolo** (STAR 2.7.11b), not Cell Ranger, because Cell Ranger is Linux-only and this analysis was run on a Mac laptop. The paper used a Drop-seq-style script with STAR 2.6.1b. Settings: `--soloType CB_UMI_Simple` (16 bp cell barcode, 12 bp UMI), no barcode whitelist, `--soloFeatures Gene`, `--soloCellFilter EmptyDrops_CR`, no BAM output. For the four-file runs the cDNA read was trimmed with `--clip3pNbases 53` to 98 bp. Pipeline scripts are in `scripts/`.

### Reference genome and transgene contig

- **Genome:** FlyBase *D. melanogaster* release r6.22 (FB2018_03), FASTA and GTF, matching the genome release used in the paper (BDGP6.22).
- **Transgene contig (`EGFP_p10`, 1,431 bp):** the paper aligned to the GAL4 and EGFP-p10 3'UTR transgene sequences, but the exact UAS-6xEGFP sequence is not available from FlyBase or the paper (the reporter was built by Gateway cloning into a p10 3'UTR vector). We therefore built a stand-in contig from standard parts: (1) the EGFP coding sequence, 720 bp, from pEGFP-N1 (GenBank U55762, CDS 679 to 1398); followed by (2) the 711 bp region downstream of GFP in Addgene plasmid 36431 (pJFRC28), positions 7824 to 8534, which holds the 666 bp p10 3'UTR plus a few flanking bases. The pJFRC plasmids carry Drosophila-codon-optimized GFP, so only their p10 region was used. The p10 UTR is not annotated in the Addgene file, so these boundaries are an estimate.
- **Annotation:** the whole contig (positions 1 to 1,431) is annotated as a single exon, so reads anywhere in EGFP or the p10 3'UTR are counted as EGFP. 10x 3' reads are expected to come from the p10 3'UTR end.
- **Not done:** we did not write alignments (no BAM), so we have not looked at how reads align to the transgene contig; this could be done. The contig is a stand-in for the real 6xEGFP construct, and EGFP reads are found in only 10 to 38% of cells from the EGFP-positive runs (0 to 6% in the EGFP-negative runs), so GFP mapping is probably not great. The GAL4 contig was omitted.

### Clustering all cells (Seurat)

Seurat v5, following the paper's settings: 800 to 10,000 UMIs and 200 to 5,000 genes per cell; at most 20% mitochondrial reads (genes starting `mt:`); genes detected in fewer than 3 cells removed; log-normalisation (scale factor 10,000); 10,000 variable features; replicate batch regressed out; 50 principal components; shared-nearest-neighbour clustering at resolution 0.2; UMAP on 50 dimensions. This gives 11,305 cells in 26 clusters (0 to 25). About 11.5% of the cells come from EGFP-positive runs.

<p><img src="scrna/figures/readme/umap_clusters.png" width="32%"> <img src="scrna/figures/readme/umap_EGFP_positive_runs.png" width="32%"> <img src="scrna/figures/readme/umap_condition.png" width="32%"></p>
<p><img src="scrna/figures/readme/umap_batch.png" width="32%"> <img src="scrna/figures/readme/umap_EGFP_expression.png" width="32%"> <img src="scrna/figures/readme/umap_UMIs_per_cell.png" width="32%"></p>

*Top row: clusters; cells from EGFP-positive runs; rested versus sleep-deprived. Bottom row: replicate batch; EGFP transgene expression; UMIs per cell.*

Top 3 marker genes per cluster:

<img src="scrna/figures/readme/dotplot_top_markers_per_cluster.png" width="100%">

### 5-HT receptor expression in all clusters

<img src="scrna/figures/readme/dotplot_5HT_receptors_all_clusters.png" width="45%">

The clusters are not named yet, and most of them are driven by the EGFP-negative population, which makes up about 88% of the cells and is brain-wide.

### Finding the dFB neurons

The paper identified R23E10-labelled neurons by EGFP, elav, nSyb and AstA-R1 (the gene whose enhancer is the R23E10 fragment). It then re-clustered the glutamatergic (VGlut-expressing) cells, in which the dorsal fan-shaped body (dFB) neurons form a distinct cluster of 323 cells, enriched for EGFP and for transcripts of genes whose enhancers label dFB neurons (AstA-R1, CG44153, Eip93F; Extended Data Fig. 1 of the paper).

We did the same. We kept VGlut-positive cells, re-clustered them, and checked those marker genes:

<p><img src="scrna/figures/readme/umap_glutamatergic_subclusters.png" width="32%"> <img src="scrna/figures/readme/dotplot_dFB_markers_glutamatergic_subclusters.png" width="32%"> <img src="scrna/figures/readme/dotplot_dFB_markers_all_clusters.png" width="32%"></p>

*Left: VGlut-positive cells re-clustered. Middle: the paper's dFB marker genes across those sub-clusters; sub-cluster 4 is high for AstA-R1, CG44153 and Eip93F, with EGFP in a subset of cells. Right: the same genes across the all-cell clusters; cluster 13 is the only one high for all of them.*

Cluster 13 of the all-cell clustering is glutamatergic sub-cluster 4: all 145 of its glutamatergic cells fall there. We call these 145 cells the candidate dFB neurons.

<img src="scrna/figures/readme/umap_dFBN_highlight.png" width="32%">

### 5-HT receptor enrichment in the candidate dFB neurons

<img src="scrna/figures/readme/dotplot_5HT_octopamine_dFBN_vs_other.png" width="60%">

*5-HT receptors, with octopamine receptors as a reference set, in the candidate dFB cluster versus all other cells. Colour is scaled average expression across the two groups.*

### Notes: why the identity of these cells is not settled

<p><img src="scrna/figures/readme/qc_dFBN_cells_per_run.png" width="32%"> <img src="scrna/figures/readme/qc_UMIs_per_cell_by_run.png" width="32%"> <img src="scrna/figures/readme/qc_EGFP_detection_by_run.png" width="32%"></p>

- The candidate dFB cluster comes almost entirely from one run: 123 of 145 cells from SRR28053846 (rested), 15 from SRR28053848 and 4 from SRR28053844 (sleep-deprived), 4 from SRR28053850 (rested), none from SRR28053840 or SRR28053842. That is 127 rested versus 19 sleep-deprived cells, so a rested versus sleep-deprived comparison is not possible, and condition is confounded with run.
- EGFP reads are found in 41% of the candidate cells, and in 10 to 38% of cells from the EGFP-positive runs overall (0 to 6% in EGFP-negative runs); the transgene contig is a stand-in (see above).
- Only 17 to 29% of the cells in each EGFP-positive run fall in clusters that are at least 70% EGFP-positive (clusters 12, 13 and 24). The rest are spread through clusters that also contain EGFP-negative cells. The sorted EGFP-positive fraction was only 0.03% of events in the paper, so a background of unlabelled cells is expected.
- Clusters 12 (147 cells) and 24 (28 cells) are 97% and 93% from EGFP-positive runs but have EGFP reads in only 13% and 0% of their cells. Cluster 1 (1,940 cells) is 25% EGFP-positive.
- Runs SRR28053840, 842, 843 and 844 have poor mapping (44 to 66% unique reads); runs 843 and 844 also have very low depth (median UMIs per cell of 476 and 880 before the 800-UMI filter).

If the candidate cells were the 23E10 dFB population marked by 5-HT2B, 5-HT2B would be enriched. Instead 5-HT2A is the receptor enriched in these cells.

<img src="2024-05-21_5HT2A-K-smV5.png" width="50%">

*Confocal image of 5-HT2A (file `2024-05-21_5HT2A-K-smV5.png`).* <!-- TODO: add genotype, tissue and imaging details -->

One possibility is that the cells found so far are the ventral FB neurons marked by the constitutive 5-HT2A stain in the image above, and not the dorsal 23E10 neurons. This has not been tested.

### Future work

We cannot name the cell types in this dataset without further information, some of which may be derivable from the Sarnataro et al. paper. We should be wary of pulling the 23E10 cells out bioinformatically: for example, filtering for cells enriched in 5-HT2B expression and re-clustering them would need good marker genes to establish the new clusters as an FB population. At the moment it is unclear whether that is possible. If a sound rationale emerges, the analysis can be continued.

Other next steps:
- Name the clusters using published fly brain atlas markers.
- Add the two large EGFP-negative replicate-3 runs (SRR28053839 and SRR28053841), which would need a pipeline fix for their read layout.
- Inspect the alignments to the `EGFP_p10` contig and test a different transgene reference.
