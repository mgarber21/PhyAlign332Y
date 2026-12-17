{\rtf1\ansi\ansicpg1252\cocoartf2761
\cocoatextscaling0\cocoaplatform0{\fonttbl\f0\fswiss\fcharset0 Helvetica;}
{\colortbl;\red255\green255\blue255;}
{\*\expandedcolortbl;;}
\margl1440\margr1440\vieww11520\viewh8400\viewkind0
\pard\tx720\tx1440\tx2160\tx2880\tx3600\tx4320\tx5040\tx5760\tx6480\tx7200\tx7920\tx8640\pardirnatural\partightenfactor0

\f0\fs24 \cf0 # Phylogenetically guided protein alignment\
\
```text\
project-root/\
\uc0\u9500 \u9472 \u9472  protein_alignment/\
\uc0\u9474    \u9500 \u9472 \u9472  database_files/\
\uc0\u9474    \u9474    \u9492 \u9472 \u9472 gene_fastas/ #raw fasta files\
\uc0\u9474    \u9474    \u9492 \u9472 \u9472 ALN_fastas/  #processed reference (.rafa) and full (.afa) alignments\
\uc0\u9474    \u9474    \u9492 \u9472 \u9472 CDHIT_files/ #processed cdhit\
\uc0\u9474    \u9500 \u9472 \u9472 TR_alignment_queries.csv # file used as input to direct code to generate ortholog fasta files\
\uc0\u9474    \u9500 \u9472 \u9472 \{TR\}_interactive_alignment.html # interactive alignment produced by alignment run for given TR\
\uc0\u9474    \u9500 \u9472 \u9472 \{TR\}PSSM-node_\{node\}_\{coord1\}to\{coord2\}.csv # saved PWM\
\uc0\u9500 \u9472 \u9472  src/ # code used create ortholog fasta files from \
\uc0\u9500 \u9472 \u9472  Candida_albicans_SC5314_A22_current_default.max.gtf\
\uc0\u9500 \u9472 \u9472  Extract_Yeast_Genomes_Database.ipynb # notebook used to generate a yeast genomes database\
\uc0\u9500 \u9472 \u9472  protein_alignment.ipynb # notebook with functions used to make alignment files\
\uc0\u9500 \u9472 \u9472  Saccharomyces_cerevisiae_S288C.max.gtf\
\uc0\u9500 \u9472 \u9472  YGDB_environment.yml #conda environment to run code and notebooks\
\
```\
\
\
## Installation\
\
Install the YGDB_environment.yml file as a conda environment to run all relevant code and notebooks\
\
```bash\
conda env create -f /path/to/YGDB_environment.yml\
```\
## Open and run notebooks\
notebook used to generate a yeast genomes database\
```\
\uc0\u9500 \u9472 \u9472  Extract_Yeast_Genomes_Database.ipynb\
```\
notebook with functions used to make alignment files\
```\
\uc0\u9500 \u9472 \u9472  protein_alignment.ipynb # \
```\
\
## License\
\
[MIT](https://choosealicense.com/licenses/mit/)}