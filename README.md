This repository contains scripts relating to the article

 > **Plant Strand-seq resolves fine-scale genome structure and reveals genome-wide patterns of DNA damage** \
 > Dylan R. Moxley*, Vincent C.T. Hanlon*, Cassandra Elphinstone, Eric Gerardo González Segovia, Yanni Wang, Daniel Chan, Loren H. Rieseberg, Peter M. Lansdorp, Marco Todesco. (* equal contributions) 

### Sister chromatid exchange (SCE) analysis
Running [breakpointr_sce_calling.R](SCEs/breakpointr_sce_calling.R) on a set of single-cell BAM files from good-quality Strand-seq libraries aligned to the HA412HOv3 sunflower genome assembly produces a callset of strand-switches which can be further filtered to generate SCE calls. [breakpointr_sce_calling.R](SCEs/breakpointr_sce_calling.R) uses [breakpointR](https://github.com/daewoooo/breakpointR) with large 5 Mb bins (to identify "big" events that are likely SCEs) and masks a set of recurrent strand-switches that are not SCEs in [bpr_residual_strand_switch_mask.bed](SCEs/bpr_residual_strand_switch_mask.bed).

We processed the resulting callset (output as 'breakPointSummary.txt' but renamed in this repo to [sces_unprocessed.txt](SCEs/sces_unprocessed.txt)) by removing: 
1. strand switches in the borderline-poor-quality libraries listed in [spurious_high_SCE_libraries.txt](SCEs/spurious_high_SCE_libraries.txt).
2. "ww-cc" and "cc-ww" strand switches (as SCEs should affect just one homolog).
3. events within 5 Mb of each other within the same cell and on the same chromosome (measured midpoint to midpoint).

The final SCE callset is in [sces_processed.txt](SCEs/sces_processed.txt). A BED file with regions in which SCEs cannot be reliably called, because of poor read mapping at telomeres and because there must be half of a 5 Mb bin on either side of an SCE to call it, is provided [here](SCEs/sce_chromosome_end_mask.bed)

### Scaffolding demonstration
Again using a set of good-quality Strand-seq libraries, but this time aligned to the HA412HOv2 sunflower genome assembly, we used [contiBAIT](https://doi.org/10.1093/bioinformatics/btx281) to break the assembly into 1 Mb pseudocontigs and re-scaffold them with Strand-seq alone. In R, `source()` the script [contibait.R](contibait.R) from a directory with (only) the good-quality BAMs.

### Misorient analysis
Strand-seq reads encode the orientation of DNA template strands at the previous cell division: so both "backwards" region in a genome assembly and polymorphic inversions generate a region in which Strand-seq reads map in the opposite orientation reads in neighbouring regions. We therefore aligned Strand-seq reads to HA412HOv2 to identify misoriented segmnents within the genome assembly. [InvertypeR](https://github.com/vincent-hanlon/InvertypeR) is run as shown in [invertyper.R](invertyper.R), pretending the sunflower reads come from a single haploid individual because it is highly homozygous, and because we are interested in assembly misorients that look like inversions in a haploid individual. We must mask some [very large misorients on chromosome 16](invertyper_soft_mask.bed) because they interfere with composite file creation. Misorient calls can be found [here](all_inversions_inc_contiBAIT.txt) with the addition of one very large misorient that InvertypeR did not find but contiBAIT did.

We wanted to compare the orientations of potentially misoriented genomic regions in the Ha412HOv2 assembly to other assemblies: this is a valuable source of orthogonal information for validation. Two scripts in this repo, contributed by [@ericgonzalezs](https://github.com/ericgonzalezs), produce and analyze alignments between the Ha412HOv2, XRQ, and HA89 sunflower assemblies for this purpose. Details can be found in [88_alignments_pipeline.sh](88_alignments_pipeline.sh) and [SyRIpipeline.sh](SyRIpipeline.sh).

### Repeat and A/B Compartment Comparisons by SCE Presence
The [`sce+repeat_correlations`](https://github.com/vincent-hanlon/plant-strandseq-sces/tree/main/sce%2Brepeat_correlations) directory contains four files for comparing repeat abundance, gene content, DNA methylation, and A/B compartment values with SCE presence or absence in 2 Mbp genomic windows. Run the files in sequence:
1. `0_HA412V3_data.bash` bash code that summarizes the datasets used in the analysis.
2. `1_HA412V3_merging_datasets.bash` contains R code that merges and summarizes each metric in 2 Mbp genomic windows. It outputs the master dataset used by the subsequent scripts.
3. `2_HA412V3_SCE_AB_repeat_correlations.bash` compares repeat abundance and A/B compartment values with SCE presence or absence in 2 Mbp genomic windows.
4. `3_HA412V3_SCE_AB_repeat_plots.bash` plots each metric’s distribution in 2 Mbp windows with and without SCEs, as well as its variation along each chromosome.

### Miscellaneous
The script [breakpointr_example.R](breakpointr_example.R) gives an example of a [breakpointR](https://github.com/daewoooo/breakpointR) run to examine Strand-seq libraries visually (e.g. for assessing quality, or for checking SCEs).
[This file](good_quality_strandseq_libraries.list) contains a list of Strand-seq libraries that passed manual quality curation ("good quality").
