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

Required R packages: ape, ggplot2, cluster and phangorn.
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


### Step 5 – BLASTP and reference selection

BLASTP was used to compare the five representative protein sequences with sequences in the NCBI database. The best matches were:

•⁠  ⁠outlet_02_seq053: Bifidobacterium longum (100% identity).
•⁠  ⁠outlet_02_seq077: Staphylococcus sp. (99.915% identity).
•⁠  ⁠outlet_05_seq032: Micrococcus luteus (100% identity).
•⁠  ⁠outlet_01_seq022: Lactiplantibacillus plantarum (99.913% identity).
•⁠  ⁠outlet_05_seq074: Brachybacterium alimentarium (99.914% identity).

All five best matches were annotated as DNA-directed RNA polymerase subunit beta (RpoB). Four reference sequences were selected for each representative sequence, giving 20 reference sequences in total.

An Escherichia coli K-12 RpoB protein (accession P0A8V2.1) was also downloaded as a candidate outgroup for the phylogenetic tree.

*Output files:*
•⁠  ⁠BLASTP result files
•⁠  ⁠Five reference FASTA files
•⁠  ⁠E. coli outgroup FASTA file

### Step 6 – Multiple sequence alignment

The five representative protein sequences, 20 reference sequences and one outgroup sequence were combined into one FASTA file. This gave a total of 26 protein sequences.

CLUSTAL Omega version 1.2.4 was used to align the sequences. The alignment was run locally on the Mac using the command line. The final alignment contained 1,555 positions.

*Output files:*
•⁠  ⁠rpoB_all_26.fasta
•⁠  ⁠rpoB_alignment.fasta

### Step 7 – Phylogenetic tree

The protein alignment was opened in R using the phangorn package. The sequences were read as amino acid data.

Evolutionary distances were calculated using the JTT model. A Neighbor-Joining tree was then made using the distance matrix.

The tree was rooted using the E. coli K-12 RpoB sequence (P0A8V2.1) as the outgroup. The final tree was saved as:

⁠ Figure3_rooted_phylogenetic_tree.png ⁠

*Software used:*
•⁠  ⁠R version 4.6.1
•⁠  ⁠phangorn
•⁠  ⁠ape
•⁠  ⁠CLUSTAL Omega version 1.2.4


### Reproducibility

The project was carried out using Bash, Python, R and command-line tools.

The following steps describe how the main analysis was completed.

1.Prepare the DNA sequences

The working folder was created and the Bash script was run:
bash
mkdir -p working_sequences
bash prepare_data.sh

2.Align the DNA sequences

The FASTA files were combined and aligned using CLUSTAL Omega.

3.Run the R analysis

The R script was used to analyse the sequences, perform PCoA and identify representative sequences.

4.Predict protein sequences

The Python script predict_orfs.py was used with Biopython to predict and translate protein sequences using translation table 11.

5.BLASTP and reference selection

BLASTP searches were carried out manually using the NCBI website. Four reference sequences were selected for each representative protein.

6.Protein alignment

The five representative proteins, 20 reference sequences and one outgroup sequence were combined into one FASTA file. CLUSTAL Omega version 1.2.4 was used to align the sequences.

7.Phylogenetic tree

The protein alignment was analysed in R using the phangorn and ape packages. The JTT model was used to calculate evolutionary distances. A Neighbor-Joining tree was built and rooted using the E. coli sequence as the outgroup.

Some steps, such as BLASTP searches, reference selection and downloading sequences, were completed manually.








