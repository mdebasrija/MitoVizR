# MitoVizR
A simple tool to find reference sequence context and pathogenic variants in the mitochondrial genome.
This started with a pain point during my mitochondrial variant QC and analysis workflow - I had to keep context-switching between my VCFs and external databases like MITOMAP to retrieve the reference sequence and gene annotations. MITOMAP has the reference FASTA sequence, but manual counting of bases is both very slow and error-prone. I wrote an R script for this, but changing parameters in every iteration is inefficient for fast spot-checks. MToolBox, our variant caller of choice, does not come bundled with gene annotations. So I wanted a lightweight tool that could stay loaded on my system, where I could just enter a position (or a range of positions), and it would give me the reference base(s) and the sequence context.

For publication-grade analysis, one should merge the compiled variant data with annotations from VEP/ANNOVAR/other gene annotation software as per standard protocols. This tool is not meant to replace that. It is meant to be an assistant that uses the standard reference mitochondrial sequence, and gives quick answers to verify if the batch-level analysis is on the right track instead of having to run the heavy analysis pipeline on the entire dataset multiple times. 

I have also added another feature to it recently - it now comes with local sequence context showing high confidence variants with their pathogenicity listed on ClinVar. Having the knowledge of the types and sequence-wide distribution of identified clinical variants may speed up the process of shortlisting potentially novel clinical variants as well.

This tool is RShiny-based, and would run locally.

## Requirements

R packages: `shiny`, `rentrez`, `Biostrings`, `tidyverse`, `BioCircos`, `DT`, `data.table`, `stringr`


