# cds-conservation-and-hotspot-analysis
This repository contains a Python-based bioinformatics pipeline built with Biopython and Matplotlib to compare nucleotide sequences, translate open reading frames, and visualize amino acid mutation hotspots.
The project consists of two dedicated analysis scripts tailored to handle distinct biological sequence architectures from NCBI FASTA files.
The first script (cd59_analysis.py) evaluates **human CD59 mRNA transcript isoforms** (NM_001127225.2 and NM_203331.3) stored in strains.fasta.
To avoid false upstream start codons (uORFs) within the 5' untranslated region (UTR), it implements a longest-ORF scanner (translate_longest_orf) that isolates the true coding sequence.
This analysis demonstrates how alternative splicing and 5' UTR length variations occur in human transcripts while strictly conserving the identical 128-amino-acid CD59 protein sequence.
The second script (viral_analysis.py) evaluates **SARS-2 viral coding sequences** (CDS) stored in viral_strains.fasta by translating directly from the primary ATG start codon.
It compares the translated viral proteins residue-by-residue to pinpoint non-synonymous amino acid substitutions across strains.
Detected mutations are grouped into 100-amino-acid bins across the protein length to highlight regions of elevated sequence variability.
Both scripts automatically generate and export high-resolution bar charts (cd59_conservation.png and viral_mutation_hotspots.png) contrasting purifying selection against viral mutation hotspots.
Built as an introductory computational biology project, this codebase establishes a modular foundation for future sequence alignment and evolutionary analysis workflows.
Next Step: The mutation coordinates identified in this pipeline serve as direct inputs for Project 2: 3D Structural Mapping, where their spatial proximity to the ACE2 interface is quantified."
