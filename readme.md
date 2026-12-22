# Phylogenetically guided protein alignment 
Align orthologs in a phylogentic database




```text
project-root/
├── protein_alignment/
│   ├── database_files/
│   │   └── gene_fastas/ #raw fasta files
│   │   └── ALN_fastas/  #processed reference (.rafa) and full (.afa) alignments
│   │   └── CDHIT_files/ #processed cdhit
│   ├── TR_alignment_queries.csv # file used as input to direct code to generate ortholog fasta files
│   ├── {TR}_interactive_alignment.html # interactive alignment produced by alignment run for given TR
│   ├── PWMplots/ #.png produced from plotting position weight matrices
│   ├── {TR}PSSM-node_{node}_{coord1}to{coord2}.csv # saved PWM
├── src/ # code used create ortholog fasta files from 
├── Candida_albicans_SC5314_A22_current_default.max.gtf
├── Extract_Yeast_Genomes_Database.ipynb # notebook used to generate a yeast genomes database
├── protein_alignment.ipynb # notebook with functions used to make alignment files
├── Saccharomyces_cerevisiae_S288C.max.gtf
├── YGDB_environment.yml #conda environment to run code and notebooks

```

## Installation

Install the YGDB_environment.yml file as a conda environment to run all relevant code and notebooks
(note this could take over an hour to solve)

```bash
conda env create -n PhyAln332Y -f /path/to/YGDB_environment.yml
```

## How it works
Run the code within Extract_Yeast_Genomes_Database.ipynb jupyter notebook  to extract the genomes database from FigShare (10.6084/m9.figshare.5854692) into your working directory.
Only need to download the following zip files from figshare:
```
  ├── 0_332yeast_genomes.zip 2.7 GB
  ├── 4_orthomcl_output.zip 610.43 MB
  ├── data_in_Figure2.zip 202.84 MB
  ├── 343taxa_speicies-name_clade-name_color-code.txt 59.46 kB


```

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

Steps:
1. Create a directory for the genomes database:
```bash
mkdir path/to/your/database
```
2. upload data from figshare to the database directory path/to/your/database
 ```
   ├── 0_332yeast_genomes.zip 2.7 GB
   ├── 4_orthomcl_output.zip 610.43 MB
   ├── data_in_Figure2.zip 202.84 MB
   ├── 343taxa_speicies-name_clade-name_color-code.txt 59.46 kB
  ```

3. Run code from Extract data notebook to open the zip files and configure the database
```
├── Extract_Yeast_Genomes_Database.ipynb
```

## Once complete, the database should have the following directories and files:
Files/directories in <span style="color: #70a3e0;">Blue</span> are generated with this code
```
├── 0_332yeast_genomes/
│   ├──332_genome_annotations/
│   │   └── cds/  # fasta files with ranamed genes and 
│   │   └── gtf/  # annotation files with ranamed genes and 
│   │   └── <span style="color: #70a3e0;">gtf_OGidx/</span>  # annotation files with renamed genes and orthoMCL links
│   │   └── pep/ # fasta files with ranamed genes and 
│   ├── 332_genome_assemblies/ # genome assembly files
│   ├── 343taxa_speicies-name_clade-name_color-code_file_locs_sorted_OG.txt # updated metadata file
│   ├── 343taxa_speicies-name_clade-name_color-code_file_locs_sorted.txt
│   ├── 343taxa_speicies-name_clade-name_color-code_file_locs.txt
│   ├── 343taxa_speicies-name_clade-name_color-code.txt
│   ├── orthomcl_output/ # all ortholog data 
├── data_in_Figure2/ # dir with time calibrated tree
│   ├── 332_2408OGs_time-calibrated_phylogeny_species-names_updated.newick 
├── 0_332yeast_genomes.zip # original upload
├── 4_orthomcl_output.zip # original upload
├── data_in_Figure2.zip # original upload
├── 343taxa_speicies-name_clade-name_color-code.txt # original upload

```


6. Run code from Protein alignment to generate ortholog files and run the alignments

### once the code has run the database directory (path/to/your/database) will have added the following subdirectories:
```
├── orthologous_pep # peptide fasta files
│   ├── gene_fastas/ #  peptide fasta files organized by gene orthologs
├── orthologous_tables # tables of orthologs
```

## Example Data
Example data provided in this repo for TRs: Met4, Matalpha2, Pho4, and Gcn4 (see protein_alignment/ folder for results)
```
├── protein_alignment/
│   ├── database_files/
│   │   └── gene_fastas/ #raw fasta files
│   │   └── ALN_fastas/  #processed reference (.rafa) and full (.afa) alignments
│   │   └── CDHIT_files/ #processed cdhit
│   ├── TR_alignment_queries.csv # file used as input to direct code to generate ortholog fasta files
│   ├── {TR}_interactive_alignment.html # interactive alignment produced by alignment run for given TR
│   ├── PWMplots/ #.png produced from plotting position weight matrices
│   ├── {TR}PSSM-node_{node}_{coord1}to{coord2}.csv # saved PWM
```


## Data source

The 332-species time-calibrated tree is from Shen *et al.* (2018), *Cell* 175:1533–1545,
[doi:10.1016/j.cell.2018.10.023](https://doi.org/10.1016/j.cell.2018.10.023). Tip names have been updated.
Please cite that paper if you use the tree.

## License

[MIT](https://choosealicense.com/licenses/mit/)
