"""This module inlcudes functions for finding, writing, and querying regions upstream of orthologous genes"""

# importing sys
import os, sys
# adding modules to the system path
sys.path.insert(0, os.path.join(os.getcwd(),'src'))

from datetime import date, datetime
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from Bio import SeqIO
import subprocess
import re
import shutil



# Import modules
from src.gene_orthologs import *
from src.BioCore import *
from src.yeast_toytree import *



YGDB_path = "/data/YGDB"
os.path.isdir(YGDB_path)

TaxaFile = os.path.join(YGDB_path,
                        "0_332yeast_genomes",
                        "343taxa_speicies-name_clade-name_color-code_file_locs_sorted_OG.txt")
Taxa =pd.read_csv(TaxaFile, sep="\t")
Taxa["species_idx"] = Taxa["species_idx"].map(str)



class upstream_writer():
    def __init__(self, gene_list, upstream_length):
        self.gene_list = gene_list
        self.upstream_length = upstream_length

        
    def upstream_finder332(self, LocusID, species_identifier, gtf_file):

         # retreive gtf file location from metadata file
            # limit search to coding sequence features
        gtf_file = gtf_file.replace("/gtf/", "/gtf_OGidx/")
        gtf = pd.read_csv(gtf_file, sep="\t")
        gtf_CDS = gtf[gtf["feature"]=="CDS"]
        

        if "cere" in species_identifier or "albicans" in species_identifier:
            # gtf_CDS["LocusID"]= gtf_CDS.apply(lambda row: row["LocusID"].replace(" ", ""), axis=1)
            chromosome_col = "chromosome"
            stop = "stop"


        else:
            chromosome_col = "seqname"
            stop = "end"

         # the chromosome in the assembyly file is identified by seqname column
         #    strand columns indicates the sequence direction

                
        chromosome = gtf_CDS[gtf_CDS["LocusID"] == LocusID][chromosome_col].iloc[0]
        strand = gtf_CDS[gtf_CDS["LocusID"] == LocusID]["strand"].iloc[0]
        
        
        
        if "MeDekortor" in LocusID:
            chromosome = "+_".join(chromosome.split("_"))


        # sequence direction is used for rules to find the coordinates
            #up_3prime is the 3' coordinate of the upstream
                #up_5prime is 5' coordinate of the upstream
        if strand == "+":    
            up_3prime = int(gtf_CDS[gtf_CDS["LocusID"] == LocusID]["start"].iloc[0])
            up_5prime= up_3prime -self.upstream_length
        else:
            up_5prime = int(gtf_CDS[gtf_CDS["LocusID"] == LocusID][stop].iloc[0])
            up_3prime= up_5prime +self.upstream_length

        return strand, chromosome, up_5prime, up_3prime
    
    def get_upstream(self, LocusID, species_identifier, gtf_file, assembly_file, uprecords):
        strand, chromosome, up_5prime, up_3prime= self.upstream_finder332(LocusID,
                                                                          species_identifier,
                                                                          gtf_file)
        with open(assembly_file) as fasta_file:
            for record in SeqIO.parse(fasta_file, 'fasta'):  # (generator) 

                if "cere" in species_identifier:
                    if f"chromosome={chromosome}]" in record.description:  
                        record.seq = record.seq[up_5prime:up_3prime]
                        record.id = f"{LocusID}_up:{str(self.upstream_length)}_strand:{strand}"
                        record.description = f"strand:{strand};{record.description}"
                        uprecords.append(record)

                elif "albicans" in species_identifier:
                    if chromosome in record.description.split(" "):  
                        record.seq = record.seq[up_5prime:up_3prime]
                        record.id = f"{LocusID}_up:{str(self.upstream_length)}_strand:{strand}"
                        record.description = f"strand:{strand};{record.description}"
                        uprecords.append(record)

                else:
                    if record.id in [chromosome]:            
                        record.seq = record.seq[up_5prime:up_3prime]
                        record.id = f"{LocusID}_up:{str(self.upstream_length)}_strand:{strand}"
                        record.description = f"strand:{strand};{record.description}"
                        uprecords.append(record)

        return uprecords

    def get_files(self, file_directory):
#         get files from directory that match the supplied list of query genes
        directory = os.path.join(YGDB_path, file_directory)
        files  = [os.path.join(directory,file) for gene in list(self.gene_list["LocusID_A"]) \
                  for file in os.listdir(directory) \
                  if gene in file]
        files = [file for LocusID in list(self.gene_list["LocusID_A"]) for file in files if LocusID in file]
        files = list(set(files))
        
        return files
    
    def get_OG_table(self, file):
        # merge OG tables with Taxa metadata
        df_OG = pd.read_csv(file, sep ="\t")
        Taxa_cols = [
            'Species name', 
            'gtf File Location',
            'cds File Location',
            'pep File Location',
            'assembly File Loc',
            'Major clade',
            'clade_order',
            'Locus_indicator',
            'species_identifier'
        ]
        
        df_OG_Taxa = pd.merge(Taxa[Taxa_cols],df_OG, on = "species_identifier", how = "right")
        df_OG_Taxa = pd.merge(df_OG_Taxa, self.gene_list["LocusID"], 
                              left_on = "LocusID_A", right_on = "LocusID", 
                              how = "right")
        df_OG_Taxa.dropna(subset = "ortho_LocusID", inplace=True)
        
        return df_OG_Taxa
    

def write_upstreams(gene_list, upstream_length=1000):

    ortho_finder(gene_list = gene_list).orthoTableGenerator()
    up_writer = upstream_writer(gene_list, upstream_length=upstream_length)
    files = up_writer.get_files(file_directory =  "orthologous_tables")
    
    
    for file in files:
        uprecords = []
        df_OG_Taxa = up_writer.get_OG_table(file)
        upstream_dir = os.path.join(YGDB_path, "orthologous_upstreams", f"{upstream_length}up")
        qLocusID = file.split("-",1)[-1].replace('-OrthoTable.tsv',"")
        if not os.path.isdir(upstream_dir):
            os.makedirs(upstream_dir)
        else:
            pass
        
        fasta_handle = os.path.join(upstream_dir, f"{qLocusID}_{upstream_length}.fasta")

        if os.path.isfile(fasta_handle):
            continue
        
        else:
            for LocusID, species_identifier, gtf_file, assembly_file in zip(df_OG_Taxa["ortho_LocusID"],
                                                                            df_OG_Taxa["species_identifier"],
                                                                            df_OG_Taxa["gtf File Location"],
                                                                            df_OG_Taxa["assembly File Loc"]):

                uprecords = up_writer.get_upstream(LocusID, species_identifier, gtf_file, assembly_file, uprecords)

            SeqIO.write(uprecords,fasta_handle,"fasta")
            
def upload_motif_files(source_path):
    dest_path = os.path.join(YGDB_path,"motif_files")
    command = f"cp {source_path}/*.meme {dest_path}"
    os.system(command)
            



def RunFIMO(motif, upstream_length, gene_list, rerun = False, thresh = 1e-2):
    
    
    motif_file = os.path.join(YGDB_path,"motif_files", f"{motif}.meme")
    out_dir = os.path.join(YGDB_path, "fimo_results", motif)
    
    if not os.path.isdir(out_dir) or rerun:
        
        temp_out_dir = os.path.join(YGDB_path,"temp_fimo_results")
        up_writer = upstream_writer(gene_list, upstream_length=upstream_length)
        files = up_writer.get_files(
            file_directory =  os.path.join("orthologous_upstreams", f"{upstream_length}up"))

        for file in files:
            geneANDlength  = os.path.basename(file).replace(".fasta", "")
            command = FIMO(motif_file = motif_file, 
                           sequence_file = file, 
                           o = temp_out_dir,
                           thresh = thresh, 
                           text=False)
            os.system(command)
            
            try:
                temp_out_file = os.path.join(YGDB_path, "temp_fimo_results", "fimo.tsv")
                # Optionally, check if the file exists
                if not os.path.exists(temp_out_file):
                    raise FileNotFoundError("fimo.tsv not found")
            except Exception as e:
                temp_out_file = os.path.join(YGDB_path, "temp_fimo_results", "fimo.txt")
            
            # temp_out_file = os.path.join(YGDB_path,"temp_fimo_results", "fimo.tsv")

            # temp_out_file = os.path.join(YGDB_path,"temp_fimo_results", "fimo.txt")
            
            if not os.path.isdir(out_dir):
                os.mkdir(out_dir)
            out_file =  os.path.join(out_dir, f"{motif}-{geneANDlength}.tsv")
            if os.path.isdir(temp_out_dir):
                shutil.copy(temp_out_file, out_file)
                shutil.rmtree(temp_out_dir)
    else:
        return 0
            

def concat_FIMOfiles(gene_list, motif, value_col, upstream_length):
    directory = os.path.join(YGDB_path, "fimo_results", motif)

    master_FIMO = pd.DataFrame()
    for FIMOfile in [f for f in os.listdir(directory) if f"_{upstream_length}" in f]:
        
        query_locusID = FIMOfile.replace(f"{motif}-", "").rsplit("_", 1)[0]
        if query_locusID in list(gene_list["LocusID"]):
            gene = gene_list[gene_list["LocusID"] == query_locusID]["gene_name"].iloc[0]
        
            FIMOfile_path = os.path.join(directory, FIMOfile)
            if os.path.isfile(FIMOfile_path):
                FIMO_table = pd.read_csv(FIMOfile_path, sep = "\t").dropna(how="any")
                if "q-value" not in FIMO_table.columns:
                    continue
                else:
                    pass
                # add columns relevant to generating a figure
                if "log10" in value_col:
                    FIMO_table[value_col] = np.multiply(np.log10(FIMO_table[value_col\
                                                                            .replace("log10(", "")\
                                                                            .replace(")", "")]), -1)
                FIMO_table.rename(columns = {"sequence name":"sequence_name"}, inplace =True)
                FIMO_table["Locus_indicator"] = FIMO_table.apply(
                    lambda row: applyLocusIndicator(row), 
                    axis=1)
                FIMO_table["motif_alt_id"] = motif
                FIMO_table["gene"] = gene
                FIMO_table["query_locusID"] = query_locusID


                # handling gene duplications:
                    # if there are duplicate results for a gene in the same species, 
                        # keep the highest scoring motif
                FIMO_table.sort_values(value_col, 
                                       ascending =False, 
                                       inplace = True)
                FIMO_table.drop_duplicates("Locus_indicator", 
                                            keep = "first", 
                                            inplace=True)
                master_FIMO = pd.concat([FIMO_table, master_FIMO])
        else:
            pass
#             FIMOfile_path = os.path.join(directory, FIMOfile)
#             if os.path.isfile(FIMOfile_path):
#                 FIMO_table = pd.read_csv(FIMOfile_path, sep = "\t").dropna(how="any")
                
#                 FIMO_table = pd.DataFrame(columns = FIMO_table.columns)
#                 master_FIMO = pd.concat([FIMO_table, master_FIMO])

    taxa_columns = [
        'Species name',
        'gtf File Location',
        'hex',
        'Major clade',
        'Locus_indicator',
        "species_names_fig2"
    ]
    

    master_FIMO_tax = pd.merge(
        Taxa[taxa_columns], 
        master_FIMO, 
        on = "Locus_indicator", 
        how = "left")
    
    master_FIMO_tax.dropna(subset = "gene", inplace=True)
    
    # quick fix for handling duplicates when it fails
    master_FIMO_tax.drop_duplicates(["Locus_indicator", "gene"],
                                            keep = "first", 
                                            inplace=True)
    
                    

    
    return master_FIMO_tax 



def pivot_FIMO(FIMO_results, meta_table, value_col):
    pivot_columns =[value_col,
             "gene", 
             "species_names_fig2"]

    pivot_FIMO = FIMO_results[pivot_columns].pivot(
        columns="gene",
        index = "species_names_fig2", 
        values = value_col
    )
    
    tree = yeast_tree()
#     sort species based on tree
    sorted_sp = tree.get_tip_labels()[::-1]
    pivot_FIMO = pd.merge(pivot_FIMO, pd.DataFrame(sorted_sp), left_index=True , right_on = 0, how = "outer")
    pivot_FIMO.set_index(0, inplace=True)
    pivot_FIMO.index.name = "species_names_fig2" 
    # pivot_FIMO = pivot_FIMO.loc[sorted_sp].T.dropna(how = "all").T
    
#     sort genes based on provided meta-data
    sorted_genes = [col for col in meta_table["gene_name"] if col in list(pivot_FIMO.columns)]
    pivot_FIMO = pivot_FIMO[sorted_genes]
    
    pivot_FIMO.fillna(-0.5, inplace=True) # sets the color for no data

    return pivot_FIMO



def FIMO_matrix(FIMO_results, meta_table,value_col):
    tree = yeast_tree()
    pivoted_FIMO = pivot_FIMO(FIMO_results, meta_table, value_col).T
    row_names = list(pivoted_FIMO.index)
    matrix = np.array(pivoted_FIMO[tree.get_tip_labels()[::-1]])

    
#     reverse flip matrix otreintation
    matrix = np.fliplr(matrix)
    
    return matrix, row_names



def motif_heatmap(motif, gene_list, meta_table,upstream_length=1000,
                 font_size= 10, stroke_width = 0.5, 
                 palette = "PurpleOrange", domain_min=-5, domain_max = 20, center = 10, reverse = False,
                 wscaler = 1.1, hscaler = 1.5, value_col = "log10(q-value)"):
    
#     get fimo data for matrix
    FIMO_results = concat_FIMOfiles(gene_list, motif, value_col, upstream_length)
    matrix, row_names = FIMO_matrix(FIMO_results, meta_table, value_col)
    
#     get tree, treestyle, heatmapstyle, and scales
    tree = yeast_tree()
    mystyle = tree_style(font_size= font_size, stroke_width = stroke_width)
    ColorMap= colormap(palette = palette, 
                       domain_min=domain_min, domain_max = domain_max, center = center, reverse = reverse)
    
    
#     get col and row names and gap settings
    
    llocator = toyplot.locator.Explicit(
        labels = row_names) 
    tlocator = toyplot.locator.Explicit(
        range(tree.ntips), 
        ["" for i in tree.get_tip_labels()[::-1]])
    col_gaps = heatmap_gaps(clade_gaps=True)
    row_gaps = heatmap_gaps(meta_table= meta_table, type_gaps = True, clade_gaps = False, row_names = row_names)
    
    
    
#     draw tree/heatmap with inputs
    canvas  = draw_heatmap_tree(tree, 
                                wscaler,hscaler, 
                                matrix, llocator, tlocator, 
                                col_gaps, row_gaps,
                                mystyle, 
                                ColorMap)
    
    save_canvas(canvas, motif)
    
    return canvas


def write_RC_to_meme():
    for memefile in os.listdir((os.path.join(YGDB_path, "motif_files"))):

        meme_table = pd.read_table(os.path.join(YGDB_path, "motif_files",memefile))

    # file1.write("Today \n")

        if len(meme_table[meme_table.iloc[:,0].str.contains("MOTIF")]) == 1:
            updatedfile = open(os.path.join(YGDB_path, "motif_files",memefile), "a")  # append mode
            lines = []

            for line in meme_table.iloc[:,0]:
                if "MOTIF" in line:
                    lines.append("\n"+line +"_RC"+"\n")

                elif [i for i in ["ALPHABET", "strands", "Background", "A", "("] if i in line]:
                    pass
                elif r"  " in line or " ":
                    lines.append("  ".join(line.split("  ")[::-1]) +"\n")
                else:
                    pass
            updatedfile.writelines(lines)
            updatedfile.close()
        else:
            pass
