"""This module inlcudes functions for finding and writing orthologous genes"""

# Import libraries
import os, sys
# adding modules to the system path
sys.path.insert(0, os.path.join(os.getcwd(),'src'))

from datetime import date, datetime
import pandas as pd
import numpy as np
from Bio import SeqIO
import re




YGDB_path = "/data/YGDB"
os.path.isdir(YGDB_path)


# make all relevant directories for storing ortholog data
os.makedirs(os.path.join(YGDB_path, "orthologous_tables"), exist_ok=True)
os.makedirs(os.path.join(YGDB_path, "orthologous_pep"), exist_ok=True)
os.makedirs(os.path.join(YGDB_path, "orthologous_cds"), exist_ok=True)
os.makedirs(os.path.join(YGDB_path, "orthologous_upstreams"), exist_ok=True)

# make all relevant subdirectories for storing ortholog data
for fasta_type in ["clade_fastas","gene_fastas"]:
    os.makedirs(os.path.join(YGDB_path, "orthologous_pep",fasta_type), exist_ok=True)
    os.makedirs(os.path.join(YGDB_path, "orthologous_cds",fasta_type), exist_ok=True)
    os.makedirs(os.path.join(YGDB_path, "orthologous_upstreams",fasta_type), exist_ok=True)


TaxaFile = os.path.join(YGDB_path,
                        "0_332yeast_genomes",
                        "343taxa_speicies-name_clade-name_color-code_file_locs_sorted_OG.txt")
Taxa =pd.read_csv(TaxaFile, sep="\t")
Taxa["species_idx"] = Taxa["species_idx"].map(str)


genomes_path = os.path.join(YGDB_path,"0_332yeast_genomes")
orthoMCLFile = os.path.join(genomes_path, "orthomcl_output", "orthomcl_clusters.txt")
df_orthoMCL = pd.read_csv(orthoMCLFile, sep = ":", header = None, names = ["OG", "OGidx"])



def FastaToDict(file):
    with open(file) as fasta_file:
        # record_dict = SeqIO.to_dict(SeqIO.parse(fasta_file, "fasta"))
        record_dict = {rec.id: rec for rec in SeqIO.parse(fasta_file, "fasta")}
    return record_dict


def retrieve_records(records, ortho_locusID, species, queryLocusID, record_dict):
    record = record_dict[ortho_locusID]
    record.id = ortho_locusID
    record.description = f"ortholog_LocusID={ortho_locusID};ortholog_species={species};query_LocusID={queryLocusID}"
    return record


def applyLocusIndicator(row, from_list = False, from_df= True):
    if from_df:
        locus = row["sequence_name"]
    elif from_list:
        locus = row
    if not re.findall(r'[YC][A-Z0-9]', locus):
        locus_ind =  locus.rsplit("_", 3)[0]
    elif re.findall(r'[Y][A-Z0-9]', locus):
        locus_ind = "Scer"
    elif re.findall(r'[C][A-Z0-9]', locus):
        locus_ind = "Calb"
    else:
        locus_ind = locus
    return locus_ind


def ortho_finder332(species_identifier, gtf_file, OGidx):

     # retreive gtf file location from metadata file
        # limit search to coding sequence features
    gtf_file = gtf_file.replace("/gtf/", "/gtf_OGidx/")
    gtf = pd.read_csv(gtf_file, sep="\t")
    gtf_CDS = gtf[gtf["feature"]=="CDS"]
    if gtf_CDS[gtf_CDS["OGidx"] == OGidx].empty:
        return 0
    new_id = gtf_CDS[gtf_CDS["OGidx"] == OGidx]["LocusID"].iloc[0]
       
    return new_id


class ortho_finder():
    def __init__(self, gene = None, gene_species=None, gene_list = None):
        
        self.gene = gene
        self.gene_species = gene_species
        self.gene_list = gene_list
        self.orthoTableDir = os.path.join(
            YGDB_path, 
            "orthologous_tables"
        )
        
    def orthoTable_multi_entry(self):
        previous_speciesID = None
        
        for LocusID, LocusID_A, speciesID in zip(self.gene_list["LocusID"],
                                                 self.gene_list["LocusID_A"],
                                                 self.gene_list["species_identifier"],
                                                ):


                
                Table_file = os.path.join(
                    YGDB_path, 
                    "orthologous_tables",
                    f"{speciesID}-{LocusID_A}-OrthoTable.tsv")
                if os.path.isfile(Table_file):
                    # If the table exists, go to the next LocusID
                    continue
                else:
                 # Generate a new table
                    df_ortho = pd.DataFrame()

                    if not previous_speciesID or previous_speciesID != speciesID:
                        Taxa_row = Taxa[Taxa["species_identifier"] == speciesID]
                        gtf_file = Taxa_row["gtf File Location"].iloc[0].replace("/gtf/", "/gtf_OGidx/")
                        gtf = pd.read_csv(gtf_file, sep = "\t")
                        gtf_CDS = gtf[gtf["feature"] == "CDS"]

                    else:
                        pass


                    OGidx = gtf_CDS[gtf_CDS["LocusID"] == LocusID_A]["OGidx"]
                    
                    if OGidx.empty:
                        continue
                    else:
                        OGidx = OGidx.iloc[0]
                    print(LocusID_A, OGidx)
                    
                    if df_orthoMCL[df_orthoMCL["OGidx"].str.contains(f" {OGidx} ")].empty:
                        # if there is no ortholog for the query, report a single 
                        today = str(date.today()).replace("-","_")
                        current_time = str(datetime.now())
                        exceptions_file = os.path.join(
                            YGDB_path, 
                            "orthologous_tables",
                            f"{today}_exceptions_report.txt"
                        )

                        with open(exceptions_file, "a") as exceptions:
                            exceptions.write(
                                f"\n {current_time} no ortholog for {OGidx}: {LocusID}"
                            )
                        continue
                    else:

                        OG_indexes = df_orthoMCL[
                            df_orthoMCL["OGidx"].str.contains(f" {OGidx} ")
                        ]["OGidx"].reset_index(drop=True)

                            #code to find the orthologous group with the highest number of orthologs
                        list_lengths =  [len(OG_index.split(" ")) for OG_index in OG_indexes]
                        loc = [i for i, OG_index in enumerate(OG_indexes)]
                        loc_length = dict(zip(loc,list_lengths))

                            # save the members of the orthologous group with the max inputs (OG_index)
                                # and the orthologous group number (OG)
                        OG_index  =  OG_indexes.iloc[max(loc_length)]
                        OG = df_orthoMCL[
                            df_orthoMCL["OGidx"].str.contains(f" {OGidx} ")
                        ]["OG"].reset_index(drop=True).iloc[max(loc_length)]
                        
                         # generate a dataframe with species and OGidx information
                        df_values = [
                            [i.split("_")[0], i] for i in OG_index.split(" ") if i != ""
                        ]
                        df_OG = pd.DataFrame(
                            df_values, columns = ["species_idx", "OGidx"]
                        )
                        df_OG = pd.merge(
                            Taxa, df_OG, on = "species_idx", how="right"
                        ).dropna(subset = f"gtf File Location")


                        for species_identifier, gtf_file, OGidx in zip(df_OG["species_identifier"],
                                                                       df_OG["gtf File Location"] ,
                                                                       df_OG["OGidx"]):
                            # generate a table:
                                # rows are the query_genes, 
                                # columns are species, 
                                # and values are locusIDs

                            ortho_LocusID = (
                                ortho_finder332(species_identifier, gtf_file, OGidx)
                            )
                            if ortho_LocusID == 0:
                                continue
                            
                            df_ortho_temp = pd.DataFrame(
                                [species_identifier, ortho_LocusID, LocusID, LocusID_A, speciesID], 
                                index = ["species_identifier", "ortho_LocusID", "LocusID", "LocusID_A", 'speciesID']
                            ).T
                            
                            df_ortho = pd.concat([df_ortho, df_ortho_temp])
                        
                        df_ortho.to_csv(
                            Table_file,
                            sep="\t",
                            index=False
                            )
                
                previous_speciesID = speciesID
                    
    def orthoTable_single_entry(self):
        LocusID = self.gene
        LocusID_A= self.gene.replace("_B", "_A")
        speciesID = self.gene_species
        df_ortho = pd.DataFrame()
        Table_file = os.path.join(
                YGDB_path, 
                "orthologous_tables",
                f"{speciesID}-{LocusID_A}-OrthoTable.tsv")
        if os.path.isfile(Table_file):
            # If the table exists, go to the next LocusID
            print(f"{Table_file} already exists")
        else:
         # Generate a new table

            Taxa_row = Taxa[Taxa["species_identifier"] == speciesID]
            gtf_file = Taxa_row["gtf File Location"].iloc[0].replace("/gtf/", "/gtf_OGidx/")
            gtf = pd.read_csv(gtf_file, sep = "\t")
            gtf_CDS = gtf[gtf["feature"] == "CDS"]




            OGidx = gtf_CDS[gtf_CDS["LocusID"] == LocusID_A]["OGidx"]
            if OGidx.empty:
                print(f"gene: {gene} not found")
            else:
                OGidx = OGidx.iloc[0]


            if df_orthoMCL[df_orthoMCL["OGidx"].str.contains(f" {OGidx} ")].empty:
                # if there is no ortholog for the query, report a single 
                today = str(date.today()).replace("-","_")
                current_time = str(datetime.now())
                exceptions_file = os.path.join(
                    YGDB_path, 
                    "orthologous_tables",
                    f"{today}_exceptions_report.txt"
                )

                with open(exceptions_file, "a") as exceptions:
                    exceptions.write(f"\n {current_time} no ortholog for {OGidx}: {gene}")
                print(f"for gene: {gene} ortholog not found, see exceptions report")
            else:

                OG_indexes = df_orthoMCL[
                    df_orthoMCL["OGidx"].str.contains(f" {OGidx} ")
                ]["OGidx"].reset_index(drop=True)

                    #code to find the orthologous group with the highest number of orthologs
                list_lengths =  [len(OG_index.split(" ")) for OG_index in OG_indexes]
                loc = [i for i, OG_index in enumerate(OG_indexes)]
                loc_length = dict(zip(loc,list_lengths))

                    # save the membesr of the orthologous group with the max inputs (OG_index)
                        # and the orthologous group number (OG)
                OG_index  =  OG_indexes.iloc[max(loc_length)]
                OG = df_orthoMCL[
                    df_orthoMCL["OGidx"].str.contains(f" {OGidx} ")
                ]["OG"].reset_index(drop=True).iloc[max(loc_length)]



                 # generate a dataframe with species and OGidx information
                df_values = [[i.split("_")[0], i] for i in OG_index.split(" ") if i != ""]
                df_OG = pd.DataFrame(df_values, columns = ["species_idx", "OGidx"])
                df_OG = pd.merge(
                    Taxa, df_OG, 
                    on = "species_idx", how="right"
                ).dropna(subset = f"gtf File Location")


                for species_identifier, gtf_file, OGidx in zip(df_OG["species_identifier"],
                                                               df_OG["gtf File Location"] ,
                                                               df_OG["OGidx"]):
                    # generate a table:
                        # rows are the query_genes, 
                        # columns are species, 
                        # and values are locusIDs

                    ortho_LocusID = (ortho_finder332(species_identifier, gtf_file, OGidx))
                    df_ortho_temp = pd.DataFrame(
                        [species_identifier, ortho_LocusID, LocusID, LocusID_A, speciesID], 
                        index = ["species_identifier", "ortho_LocusID", "LocusID", "LocusID_A", 'speciesID']
                    ).T
                    
                    df_ortho = pd.concat([df_ortho, df_ortho_temp])
                df_ortho.to_csv(
                    Table_file,
                    sep="\t",
                    index=False
                    )
                
                
    
    def orthoTableGenerator(self):


        if self.gene and self.gene_species:
            self.orthoTable_single_entry()

        elif not self.gene_list.empty:

            self.orthoTable_multi_entry()
            
    def orthoMetaGenerator(self):
        
         # run orthotable generator
        self.orthoTableGenerator()
        
        # loop through orthotable directory
        
        files  = [
            os.path.join(self.orthoTableDir,file) \
            for gene in list(self.gene_list["LocusID_A"]) \
            for file in os.listdir(self.orthoTableDir) \
            if gene in file
                 ]
        files = [
            file for LocusID in list(self.gene_list["LocusID_A"])\
            for file in files if LocusID in file
        ]
        
        files = list(set(files))

        
        
         # concatenate existing ortholog table files from my gene_list of interest
        df = pd.DataFrame()
        for file in files:
            df_temp = pd.read_csv(file, sep ="\t")
            df = pd.concat([df, df_temp])  
        
            
        # merge Taxa metadata with concatenated orthotables 
        Taxa_cols = [
            'Species name', 
            'gtf File Location',
            'cds File Location',
            'pep File Location',
            'Major clade',
            'clade_order',
            'Locus_indicator',
            'species_identifier'
        ]
        Taxa_w_gene_list = pd.merge(
            Taxa[Taxa_cols],df, 
            on = "species_identifier", 
            how = "right"
        )
        
        Taxa_w_gene_list = pd.merge(
            Taxa_w_gene_list, 
            self.gene_list[
                ["LocusID_A", "gene_name"]
            ],
            on = "LocusID_A", 
            how = "right"
        )
        Taxa_w_gene_list.dropna(
            subset = "ortho_LocusID", 
            inplace=True
        )
        
        return Taxa_w_gene_list



class writeFasta(ortho_finder):
    # iterate through concatenated dataframe to write pep or cds fasta files:
    # by species
        # or
    # by query gene

    # give option to exlude duplicated genes:
        # instances where there are multiple orthologs identified from single species:
                # - drop this subject species
            # or
    # instances where the orthologous group includes multiple genes from the query genome:
                # - drop this query gene
    # species fasta
    # one fasta file including all genes in gene_list in another species
        # >subject_locusID subject_species query_locusID query_species
    #         sequence
    def __init__(self, by_gene = True, by_species = False, 
                 gene_species = None,
                 gene_list_file = None, gene_list = None, gene = None,
                 clade= None, file_type = "pep",
                 exclude_paralous_queries = True, exclude_paralogs = True
                ):
        
        self.gene = gene
        self.gene_species = gene_species
        self.gene_list = gene_list
        self.orthoTableDir = os.path.join(
            YGDB_path, 
            "orthologous_tables"
        )
        self.Taxa_w_gene_list = self.orthoMetaGenerator()
        self.by_gene = by_gene
        self.by_species = by_species
        self.clade = clade
        self.file_type = file_type
        self.exclude_paralogs = exclude_paralogs
        self.exclude_paralogous_queries = exclude_paralous_queries
        
         # define a time by major clade 
            # --> need to revisit this!
        if clade:
            self.Taxa_w_gene_list = self.Taxa_w_gene_list[self.Taxa_w_gene_list['Major clade'] == self.clade]

        
        
        if gene_list_file:
            #pass a file name to the function
            self.gene_list = pd.read_csv(os.path.join(queries_path, gene_list_file)) 
        elif not gene_list.empty:
            #pass a dataframe to the function overrides gene_list_file
            self.gene_list = gene_list 
        else:
            raise ValueError("Must provide a file or a dataframe including list of genes")
    
    def HandleParalogs(self, species):
    
        Taxa_w_gene_list_sp = self.Taxa_w_gene_list[self.Taxa_w_gene_list["species_identifier"]== species]
        if self.exclude_paralogs and self.exclude_paralous_queries: 
            Taxa_w_gene_list_sp_deduplicated = Taxa_w_gene_list_sp.drop_duplicates(
                "ortho_LocusID", 
                keep  = False, 
            )
            Taxa_w_gene_list_sp_deduplicated = Taxa_w_gene_list_sp_deduplicated.drop_duplicates(
                "LocusID", 
                keep  = False, 
            )
            return Taxa_w_gene_list_sp_deduplicated
        
        elif self.exclude_paralogous_queries:
            Taxa_w_gene_list_sp_deduplicated = Taxa_w_gene_list_sp.drop_duplicates(
                "LocusID", 
                keep  = False, 
            )
            return Taxa_w_gene_list_sp_deduplicated
        
        elif self.exclude_paralogs:
            Taxa_w_gene_list_sp_deduplicated = Taxa_w_gene_list_sp.drop_duplicates(
                "Locus_indicator", 
                keep  = False, 
            )
            return Taxa_w_gene_list_sp_deduplicated
        
        else:
            return Taxa_w_gene_list_sp
        
        

    
    def writebySpecies(self):
        for species, file in zip(
            self.Taxa_w_gene_list["species_identifier"].unique(),
            self.Taxa_w_gene_list[f"{self.file_type} File Location"].unique()
            ):
            records = []
            record_dict = FastaToDict(file)



            Taxa_w_gene_list_sp = self.HandleParalogs(species)

            for ortho_locusID, queryLocusID, query_species in zip(
                Taxa_w_gene_list_sp["Locus_indicator"], 
                Taxa_w_gene_list_sp["LocusID"],
                Taxa_w_gene_list_sp["speciesID"]
            ):

                
                if self.clade:
                    out_fasta = os.path.join(YGDB_path, 
                                         f"orthologous_{self.file_type}",
                                         "clade_fastas",
                                         f"{self.clade}_{species}_orthologs_to_{query_species}.fasta"
                                        )

                else:
                    out_fasta = os.path.join(YGDB_path, 
                                         f"orthologous_{self.file_type}",
                                         "clade_fastas",
                                         f"AllClades_{species}_orthologs_to_{query_species}.fasta"
                                        )
                
                
                if ortho_locusID in record_dict.keys():
                    record = retrieve_records(records, ortho_locusID, species, queryLocusID, record_dict)
                    records.append(record)
                else:
                    continue

            SeqIO.write(records, out_fasta, 'fasta')
                
    def write(self, queryLocusID, gene_name, out_fasta):
        
        
        Taxa_w_gene_list_gene = self.Taxa_w_gene_list[
            self.Taxa_w_gene_list["gene_name"] == gene_name
        ]
        
        records = []
        for ortho_locusID, species, file in zip(
            Taxa_w_gene_list_gene["ortho_LocusID"], 
            Taxa_w_gene_list_gene["species_identifier"],
            Taxa_w_gene_list_gene[f"{self.file_type} File Location"]

        ):                      


            sp_record_dict = FastaToDict(file)

            if ortho_locusID in sp_record_dict.keys():
                record = retrieve_records(records, ortho_locusID, species, queryLocusID, sp_record_dict)

                records.append(record)

            else:
                    pass
        if records:
            SeqIO.write(records, out_fasta, 'fasta')
        else:
            print(f"no records for {queryLocusID}_{gene_name}")

        
        
    def writebyGenes(self):
        records = []

        for queryLocusID, gene_name, query_species in zip(self.gene_list["LocusID_A"], 
                                                          self.gene_list["gene_name"],
                                                          self.gene_list["species_identifier"]
                                                         ):
            

            if self.clade:
                    out_fasta = os.path.join(YGDB_path, 
                                         f"orthologous_{self.file_type}",
                                         "gene_fastas",
                                         f"{self.clade}_{queryLocusID}_{gene_name}"
                                        )
            else:
                out_fasta = os.path.join(YGDB_path, 
                                         f"orthologous_{self.file_type}",
                                         "gene_fastas",
                                         f"{queryLocusID}_{gene_name}"
                                        )

            if os.path.isfile(out_fasta):
                    existing_record_dict = FastaToDict(out_fasta)
                    if existing_record_dict:
                        continue
                    else:
                        print(f"{queryLocusID}_{gene_name} needs updating")
                        self.write(queryLocusID, gene_name, out_fasta)
            else: 
                self.write(queryLocusID, gene_name, out_fasta)
                                
            