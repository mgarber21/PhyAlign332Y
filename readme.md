# Phylogenetically guided protein alignment 
Align orthologs in a phylogentic database




```text
project-root/
├── protein_alignment/
│   ├── database_files/
│   │   └──gene_fastas/ #raw fasta files
│   │   └──ALN_fastas/  #processed reference (.rafa) and full (.afa) alignments
│   │   └──CDHIT_files/ #processed cdhit
│   ├──TR_alignment_queries.csv # file used as input to direct code to generate ortholog fasta files
│   ├──{TR}_interactive_alignment.html # interactive alignment produced by alignment run for given TR
│   ├── PWMplots/ #.png produced from plotting position weight matrices
│   ├──{TR}PSSM-node_{node}_{coord1}to{coord2}.csv # saved PWM
├── src/ # code used create ortholog fasta files from 
├── Candida_albicans_SC5314_A22_current_default.max.gtf
├── Extract_Yeast_Genomes_Database.ipynb # notebook used to generate a yeast genomes database
├── protein_alignment.ipynb # notebook with functions used to make alignment files
├── Saccharomyces_cerevisiae_S288C.max.gtf
├── YGDB_environment.yml #conda environment to run code and notebooks

```

## Installation

Install the YGDB_environment.yml file as a conda environment to run all relevant code and notebooks

```bash
conda env create -f /path/to/YGDB_environment.yml
```

## How it works
Run the code within Extract_Yeast_Genomes_Database.ipynb jupyter notebook  to extract the genomes database from FigShare (10.6084/m9.figshare.5854692) into your working directory.

After exctracting the database, run the functions in protein_alignment.ipynb.
Run the code within this notebook to generate a cache of ortholog tables and fasta files for orthologs proteins of interest in your working directory.
Queries are provided with protein_alignment/TR_alignment_queries.csv
Run the code within this notebook to create phylogenetically guided alignment for proteins of interest.
Code generates an interactive alignment file that is sorted by the order of the tips in the phylogenetic tree.

### Open and run notebooks
notebook used to generate a yeast genomes database
```
├── Extract_Yeast_Genomes_Database.ipynb
```
notebook with functions used to make alignment files
```
├── protein_alignment.ipynb
```

## Example Data
Example data provided for TRs: Met4, Matalpha2, Pho4, and Gcn4 (see protein_alignment/ folder for results)
```
├── protein_alignment/
│   ├── database_files/
│   │   └──gene_fastas/ #raw fasta files
│   │   └──ALN_fastas/  #processed reference (.rafa) and full (.afa) alignments
│   │   └──CDHIT_files/ #processed cdhit
│   ├──TR_alignment_queries.csv # file used as input to direct code to generate ortholog fasta files
│   ├──{TR}_interactive_alignment.html # interactive alignment produced by alignment run for given TR
│   ├── PWMplots/ #.png produced from plotting position weight matrices
│   ├──{TR}PSSM-node_{node}_{coord1}to{coord2}.csv # saved PWM
```

## Data source

The 332-species time-calibrated tree is from Shen *et al.* (2018), *Cell* 175:1533–1545,
[doi:10.1016/j.cell.2018.10.023](https://doi.org/10.1016/j.cell.2018.10.023). Tip names have been updated.
Please cite that paper if you use the tree.

## License

[MIT](https://choosealicense.com/licenses/mit/)
