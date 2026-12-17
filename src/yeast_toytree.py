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

import toytree       # a tree plotting library
import toyplot       # a general plotting library
import toyplot.svg

from src.gene_orthologs import *


YGDB_path = "/data/YGDB"
os.path.isdir(YGDB_path)

TaxaFile = os.path.join(YGDB_path,
                        "0_332yeast_genomes",
                        "343taxa_speicies-name_clade-name_color-code_file_locs_sorted_OG.txt")
Taxa =pd.read_csv(TaxaFile, sep="\t")
Taxa["species_idx"] = Taxa["species_idx"].map(str)


def yeast_tree():

    tree_path = os.path.join(YGDB_path,
                             "data_in_Figure2")
    tree_file = os.path.join(tree_path, "332_2408OGs_time-calibrated_phylogeny_species-names_updated.newick")
    tree = toytree.tree(tree_file, tree_format=1)
    
    return tree


def tree_colors():
    color_dict = dict(zip(
        list(Taxa["species_names_fig2"]),
        list(Taxa["hex"]))
                     )
    
    return color_dict


def set_style_from_tree(NodeSize_leaf = 3, NodeSize_branch = 0):
    tree = yeast_tree()
    color_dict = tree_colors()
    # traverse the tree and modify nodes (add new 'color' feature)
    for node in tree.treenode.traverse():
        if node.is_leaf():
            node.add_feature('color', color_dict[node.name])
            node.add_feature('size', NodeSize_leaf)

        else:
            node.add_feature('color', "#ffffff")
            node.add_feature('size', NodeSize_branch)

    colors = tree.get_node_values('color', show_root=1, show_tips=1)
    node_sizes = tree.get_node_values('size', show_root=1, show_tips=1)
    
    return colors, node_sizes


def tree_style(font_size= 10, stroke_width = 0.5):
    
    colors, node_sizes = set_style_from_tree()
    mystyle = {
        "tip_labels":False,
        "node_colors":colors,
        "node_sizes":node_sizes, 
        "layout": 'd',
        "edge_type": 'p',
        "edge_style": {
            "stroke-width": stroke_width,
        },
        "tip_labels_style": {
            "font-size": f"{font_size}px"
        },
        "node_labels": False,
    }
    
    return mystyle


def heatmap_gaps(meta_table=pd.DataFrame(), clade_gaps = True, type_gaps = False, row_names=None):
    gaps = []
    if type_gaps and meta_table.empty:
        print("error: need to supply meta_table")
    elif type_gaps and not meta_table.empty:
        meta_table = meta_table[meta_table["gene_name"].isin(row_names)]
        meta_table.reset_index(inplace=True)
        
        last_row = meta_table["type"].iloc[0]

        for i, row in enumerate(meta_table["type"]): 
            if last_row!=row:
                gaps.append(i-1)
            else:
                pass

            last_row = row 
        gaps = gaps[::-1]    
        
    if clade_gaps:
        
        last_clade = Taxa["Major clade"].iloc[0]
        
        for i, clade in enumerate(Taxa["Major clade"]):

            if last_clade!=clade:
                gaps.append(i)
            else:
                pass

            last_clade=clade 
        gaps = gaps[::-1] 
    
    return gaps


def colormap(palette = "PurpleOrange", domain_min=-7, domain_max = 10,center=3, reverse = False, save_color_bar=False, show = True, no_data = -.5):
    colormap = toyplot.color.brewer.map(palette, domain_min=domain_min, domain_max=domain_max, center=center, reverse=reverse)
    
    if save_color_bar:
         # make canvas for colorbar
        width = 250
        canvas = toyplot.Canvas(width= width+10, height=50)
        numberline = canvas.numberline(bounds = (75,width,0,50), spacing=10, padding=5, max=domain_max , min=0)
        numberline.scatterplot(np.linspace(0,domain_max, domain_max), color = "k", marker="|", size=1)
        numberline.colormap(colormap, style={"stroke-width":1}, width=7)
        canvas.text(x = width/2+75/2, y = 4, 
                   text  ="Log<sub>10</sub>(q-value)", 
                   style={"font-size":"12px"},
                   # color = "#000000"
                   )

        blank = canvas.cartesian(bounds = (5,60,10,35))
        blank.scatterplot(a = 0, b = 0,
                          size = 10, marker = "s", 
                          color = colormap.colors(no_data))

        blank.text(a = 0, b = 50, 
                   text  = "no data for<br/>ortholog", 
                   style={"font-size":"10px"},
                   color = "#000000")
#         create save directory for colorbar
        today = date.today()
    
        save_dir = os.path.join(os.getcwd(), "FIMO_figures")
        if not os.path.isdir(save_dir):
            os.mkdir(save_dir)
        else:
            pass

        toyplot.svg.render(canvas, os.path.join(save_dir, f"{today}_color_bar.svg"))
        
    else:
        return colormap


def draw_heatmap_tree(tree, 
                      wscaler,hscaler, 
                      matrix, llocator, tlocator, 
                      col_gaps, row_gaps,
                      mystyle, 
                      colormap):
    
    canvas = toyplot.Canvas(width=500*wscaler, height=600*hscaler);

    # add tree
    axes = canvas.cartesian(
        bounds=(wscaler*45-4, 475*wscaler-1, 0, 80), 
        show = False)

    tree.draw(axes=axes,  
              **mystyle
              )

    table = canvas.matrix(
        (matrix, colormap),
        bounds=(0+25,500*wscaler, 40, 600*hscaler),
        tshow=True,
        lshow=True,
        margin=5,
        llocator=llocator,
        tlocator = tlocator
    )


    # # style the gaps between cells
    table.body.gaps.columns[col_gaps] = 0.1#.75
    table.body.gaps.rows[row_gaps] = 3
    
    return canvas


# def save_heatmap():
    
def save_canvas(canvas, motif):
    today = date.today()
    
    save_dir = os.path.join(os.getcwd(), "FIMO_figures")
    if not os.path.isdir(save_dir):
        os.mkdir(save_dir)
    else:
        pass
    
    toyplot.svg.render(canvas, os.path.join(save_dir, f"{today}_{motif}.svg"))

