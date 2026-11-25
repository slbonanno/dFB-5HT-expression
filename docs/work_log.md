Work log
========

Source paper and data
---------------------
- Paper: Sarnataro et al., Miesenbock lab, Nature 645 (2025), "Mitochondrial origins of the pressure to sleep" (doi 10.1038/s41586-025-09261-y).
- Data: GEO GSE256379 (BioProject PRJNA1079309, SRA study SRP491054). The GEO series had no processed matrices, so raw reads were used.
- Design: 3 biological replicates x rested/sleep-deprived x EGFP+ (R23E10>6xEGFP) and EGFP- flow-through (FT). 12 runs (SRR28053839-SRR28053850). Run-to-sample mapping is in metadata/sample_map.csv, matched through GEO sample names.
- Paper methods: 10x Chromium v3/v3.1, NovaSeq 6000; Drop-seq pipeline plus STAR 2.6.1b against BDGP6.22 with GAL4 and EGFP-p10 3'UTR transgene sequences (FlyBase FB2018_03 names); Seurat 4.1 (800-10,000 UMIs, 200-5,000 genes, 50 PCs, Louvain resolution 0.2, FindMarkers with Bonferroni-corrected Wilcoxon).

Download (2026-11-24)
---------------------
- SRA accession list and run table from the SRA Run Selector; kept in metadata/.
- sra-tools installed in conda env "sra" (bioconda; sra-tools is not in Homebrew). Raw data stored on an external drive at /Volumes/Lexar/sarnataro-2023 (sra/, fastq/), not in this repo.
- prefetch skipped the two largest runs (SRR28053839, SRR28053841) because of its default 20 GB limit; downloaded with --max-size u. Total 84 GB of .sra.
- Test conversion of SRR28053849 with fasterq-dump --split-files --include-technical: 1.9 GB .sra became about 30 GB FASTQ (about 16x), so full conversion of all runs at once does not fit on the drive. Decision: convert, align and delete FASTQs one run at a time.
- Read layout (SRR28053849): read 1 = 28 bp (16 bp cell barcode + 12 bp UMI), read 2 = 98 bp cDNA, read 3 = 8 bp index. Runs with 322 bp spot length (replicate 3) have a different layout; the pipeline auto-detects the 28 bp barcode read and the longest cDNA read per run.

Decisions
---------
- Cell Ranger is Linux-only; the authors used the Drop-seq pipeline. STARsolo is used here as the macOS-compatible equivalent (barcode extraction, STAR alignment, UMI counting).
- Only the EGFP+ runs are processed first: SRR28053840, 42, 44, 46, 48, 50. EGFP- runs (including the two 22-25 GB runs) are deferred.
- STARsolo settings: CB_UMI_Simple, CB 1-16, UMI 17-28, no barcode whitelist (matches the paper's shoulder-based cell calling), EmptyDrops_CR cell filter, Gene features, no BAM.
- Reference: FlyBase dmel r6.22 (FB2018_03) FASTA and GTF, matching the paper, plus a transgene contig.

Transgene contig
----------------
- The reporter is UAS-6xEGFP, built by Gateway cloning from standard eGFP entry clones into a p10 3'UTR destination vector (Shearin et al. 2013; Stowers lab). Its sequence is not downloadable from FlyBase or the paper.
- EGFP_p10 contig = standard EGFP CDS (720 bp) from pEGFP-N1, GenBank U55762, CDS 679..1398 (reference/sources/u55762.gb), followed by the region downstream of GFP in Addgene plasmid 36431 (pJFRC28), positions 7824..8534 (711 bp), which contains the 666 bp p10 3'UTR plus a few flanking bases (reference/sources/addgene-plasmid-36431-sequence-45573.gbk). The p10 UTR is not annotated in that file, so these boundaries are an estimate.
- The pJFRC plasmids carry Drosophila-codon-optimized GFP, so only their p10 UTR region is used.
- GAL4 contig omitted for now: a yeast GAL4 CDS has none of the vector 3' end that 3' reads come from, and the EGFP+ cells are already sorted.

Pipeline
--------
- scripts/sarnataro_gfp_pipeline_v4_20261125.sh: builds the STAR index, then for each run converts to FASTQ, aligns with STARsolo, keeps the matrix and deletes the FASTQs. Resumable.

Status
------
- Done: data downloaded, metadata mapped, EGFP CDS extracted (720 bp, begins ATGGTGAGCAAGGGCGAGGAGCTGTTC).
- Pending: p10 region verification (expect 711 bp), build of reference/derived/transgenes.fa, overnight pipeline run, Seurat analysis in R.

Reference download
------------------
- ftp.flybase.net failed the TLS handshake from the command line (both curl builds); FlyBase's archive is now served from s3ftp.flybase.org. Files used: releases/FB2018_03/dmel_r6.22/fasta/dmel-all-chromosome-r6.22.fasta.gz and releases/FB2018_03/dmel_r6.22/gtf/dmel-all-r6.22.gtf.gz, saved in /Volumes/Lexar/sarnataro-2023/ref_flybase.
