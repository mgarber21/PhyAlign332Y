"""This module inlcudes functions for Traversing the a given phylogenetic tree over a specified node-time"""

import sys, os
# adding modules to the system path
sys.path.insert(0, os.path.join(os.getcwd(),'src'))

from src.gene_upstreams import *
from src.yeast_toytree import *

from Bio.Align.Applications import MuscleCommandline, MafftCommandline
from Bio import AlignIO
from Bio.Align import AlignInfo
from Bio.Seq import Seq


import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
import seaborn as sns
import logomaker as lm


np.set_printoptions(formatter={'float_kind': lambda x: "%.1f" % x}) # this will format the floats as 0.0 instead of 0.


class Tree_Traverser():
    def __init__(self, tree =None, NodeTime = 1.5):
        
        if not tree:
            self.tree = yeast_tree()
        else:
            self.tree =tree        
        
        self.NodeTime = NodeTime
        
        

    def traverse_tree(self):
        tip_labels = {}
        tip_labels[None] = []
        nodes = []
        previous_node_idx = None

        for node in self.tree.treenode.traverse("preorder"):
            T = node.height

            if T > self.NodeTime:
                pass
            else:
                tip_labels[node.idx] = self.tree.get_tip_labels(node.idx)
                lst1, lst2 = tip_labels[previous_node_idx], self.tree.get_tip_labels(node.idx)

                if sorted(list(set(lst1) | set(lst2)))  != sorted(lst1):
                    nodes.append(node.idx)
                    previous_node_idx = node.idx

        return nodes
    
    def show_traversed_nodes(self, node_color = toytree.colors[1], node_size = 5, line_color=toytree.colors[1], line_thickness = 2):
        nodes = self.traverse_tree()
        T = self.NodeTime
        for node in self.tree.treenode.traverse():
            if node.idx in nodes:
                node.add_feature('color', node_color)
                node.add_feature('size', node_size)

            else:
                node.add_feature('color', "#ffffff")
                node.add_feature('size', 0)

        colors = self.tree.get_node_values('color', show_root=1, show_tips=1)
        sizes = self.tree.get_node_values('size', show_root=1, show_tips=1)
        
        
        canvas, axes, mark = self.tree.draw(
            width=1000,
            height=300,
            tip_labels=False,
            tip_labels_align=True,
            layout='d',
            node_labels=False, 
            node_sizes=sizes,
            node_colors=colors
        )

        # show the axes coordinates
        axes.show = True
        axes.x.show = False
        axes.y.ticks.show = True

        # overlay a grid
        # axes.vlines(np.arange(0, 13, 2), style={"stroke": "red", "stroke-dasharray": "2,4"})
        axes.hlines(np.arange(0, 4.5, 0.5), style={"stroke": "grey", "stroke-dasharray": "3,3", "opacity":"0.5"});
        axes.hlines([T], style={"stroke": line_color, "stroke-dasharray": f"{line_thickness},2", "stroke-width": line_thickness});


    def speciesINnode(self):
        # return a dataframe of unique nodes and tips and metadata from Taxa
        nodes = self.traverse_tree()

        tips_list = []
        for node in nodes:
            tips_list.append(self.tree.get_tip_labels(idx=node))
        df_nodes = pd.DataFrame([nodes, tips_list], index=["node", "species_names_fig2"]).T.explode("species_names_fig2")
        df_nodes_Meta  = pd.merge(df_nodes, 
                                  Taxa[["species_names_fig2","Species name", "Major clade", 
                                        "species_identifier",'hex', "Locus_indicator"]], 
                                  on = "species_names_fig2")
        return df_nodes_Meta 

    
class NodeUpstreams(Tree_Traverser):

    def __init__(self, tree =None, queries_path=None, gene_list_file = None, gene_list = None, 
                 upstream_length  = 1000, NodeTime=1.2):
        
        
        self.NodeTime = NodeTime
        Tree_Traverser.__init__(self, self.NodeTime) #initialize inheritance from the tree traverser here
         # inheritance of species per node and tree with nodes specified
        
        if not tree:
            self.tree = yeast_tree()
        else:
            self.tree =tree
        
        self.df_speciesINnode = Tree_Traverser.speciesINnode(self)
        
        
        
        if gene_list_file:
            self.gene_list = pd.read_csv(os.path.join(queries_path, gene_list_file)) #pass a file name to the function
        elif not gene_list.empty:
            self.gene_list = gene_list #pass a dataframe to the function overrides gene_list_file
        else:
            raise ValueError("Must provide a file or a dataframe including list of genes")
            
        write_upstreams.__init__(self, gene_list =  self.gene_list, upstream_length =upstream_length) #initialize inheritance from write upstreams here
    
    
    
    def show_tree(self):
            self.show_traversed = Tree_Traverser.show_traversed_nodes(self)  