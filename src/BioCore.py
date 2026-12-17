
# importing sys
import os, sys
# adding modules to the system path
sys.path.insert(0, os.path.join(os.getcwd(),'src'))

from datetime import date, datetime
import pandas as pd
import numpy as np
import matplotlib.pyplot as plt
from Bio import SeqIO



# FIMO
def FIMO(motif_file, sequence_file, o, thresh = 1e-4, text=True):

   
    options = []
    inputs = []
    if text:
        options.append("--text")
        inputs.append("")
    command_list = []
    
    options.extend(
        [
            "-o",
            "--verbosity",
            "-thresh",
            motif_file,#motif file
            sequence_file #sequence file
        ])
    
    inputs.extend(
        [
            o,
            "1",
            thresh,
            "",
            "",
        ])
    
    for option, input_ in zip(options, inputs):

        command_list.append(f"{option} {input_}".rstrip(" "))
        
    return "fimo " + " ".join(command_list)