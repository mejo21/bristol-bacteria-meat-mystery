# Bristol Bacteria Meat Mystery

## Project Overview

This project analyses 100 bacterial DNA sequences from eight fictional food outlets in Bristol to investigate 
bacterial sequence groups and identify the encoded protein.

## Data Preparation

The Bash script prepare_data.sh processes 100 FASTA files, adds outlet identifiers to the sequence headers, and 
saves the results in working_sequences.

## How to Run

With the original outlet folders in place, run ⁠ mkdir -p working_sequences ⁠ first, then ⁠ bash prepare_data.sh ⁠.




## Step 2 - Identify sequence groups

Run the following commands from the project directory.

~~~bash
cat working_sequences/*.fasta > all_sequences.fasta
conda create -n meat_alignment --override-channels -c conda-forge -c bioconda --strict-channel-priority clustalo=1.2.4
conda activate meat_alignment
clustalo -i all_sequences.fasta -o alignment_clustalo.fasta --seqtype=DNA --outfmt=fasta
conda deactivate
Rscript --vanilla analysis.R
~~~

Required R packages: ape, ggplot2 and cluster.
For an existing installation, reuse the Conda environment.
If the alignment already exists, reuse it or run in a clean directory.

### Methodological rationale

Clustal Omega was selected to align DNA sequences before calculating pairwise distances.

JC69 was chosen as a simple evolutionary distance model, assuming equal nucleotide frequencies and substitution rates.

PCoA was used to visualise sequence relationships, retaining ten coordinates for k-means clustering.

K-means was used to identify sequence groups, with 25 random starts to reduce sensitivity to initial cluster centres.

Silhouette analysis was used to evaluate clustering solutions from 2 to 10 groups. Five groups were selected because they achieved the highest mean silhouette score (0.80583).

## Step 3 - Selecting representative sequences

The closest sequence to each cluster centre was selected using Euclidean distances across 10 PCoA axes.

### Output files
•⁠  ⁠representative_sequences.fasta
•⁠  ⁠representative_sequences.csv

## Step 4 - ORF prediction and translation
 I used Python (3.14.9) and Biopython (1.88), based on Week 8 Exercise 8.3, with some AI help.
I checked six reading frames with Table 11. Frame 0 on the forward strand gave the longest ORF for all five sequences, but the start of outlet_05_seq032 was not clear.
I saved the five protein sequences and checked them for stop symbols.
Run the script
python predict_orfs.py
Output files
- predict_orfs.py
- predicted_proteins.fasta