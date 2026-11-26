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

## Part 2: single-cell expression of 5-HT receptors (in progress)

Reanalysis of the fly sleep-deprivation single-cell RNA-seq data of Sarnataro et al. (Nature 645, 2025; GEO GSE256379), restricted to the GFP+ (23E10) and GFP- fractions of a few replicates. Raw reads are re-aligned with STARsolo (10x v3 chemistry) to FlyBase dmel r6.22 plus an EGFP transgene contig; see `scripts/`. Expression of 5-HT receptor genes in the 23E10 cells will be added here.
