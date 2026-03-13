# Import libraries

import os
import pandas as pd
import networkx as nx
import matplotlib.pyplot as plt
import numpy as np
from itertools import combinations
from collections import Counter

# Define Key Functions

# 1. Generate the two degree distributions of a general directed graph
# in_dgree: number of nodes that project to the target node
# out_degree: number of nodes that the target node project to

def get_degree_distributions(G):
    
    # extract in_degree and out_degree sequences for all nodes
    in_degrees = [d for n, d in G.in_degree()]
    out_degrees = [d for n, d in G.out_degree()]
    
    # use Counter to count the times of each degree appears
    in_dist = Counter(in_degrees)
    out_dist = Counter(out_degrees)
    
    return in_dist, out_dist

# 2. The degree distributions histogram plot 

def plot_bar(dist_dict, title, color, ax):
    # prepare x_axes: degree number, y_axes: number of nodes that have this degree number
    # ensure the degree number covers from 0 to the max degree, even some degree number correspond to 0 number of nodes
    max_deg = max(dist_dict.keys()) if dist_dict else 0
    x_values = list(range(max_deg + 1))
    y_values = [dist_dict.get(d, 0) for d in x_values]
    
    ax.bar(x_values, y_values, color=color, edgecolor='black', alpha=0.8)
    ax.set_title(title, fontsize=14)
    ax.set_xlabel('Degree')
    ax.set_ylabel('Number of Nodes')
    ax.set_xticks(x_values)

# 3. Get the 13 dinstinct types of 3_nodes motifs

def get_all_3_node_motifs():
   
    motifs = []
    # run over all possible edge connection patterns between 3 nodes:
    # between 3 nodes, there are 6 directed edges. Each edge can be on or off. So there are 2^6=64 combinations.
    # filter our unconnected and ismorphic patterns--remain 13 distinct types
    
    for i in range(64):
        g = nx.DiGraph()
        g.add_nodes_from([0, 1, 2])
        edges = [(0,1), (0,2), (1,0), (1,2), (2,0), (2,1)]
        for j in range(6):
            if (i >> j) & 1:
                g.add_edge(*edges[j])
        
        # all motifs must be weakly connected(each node is directly or indirectly connected)
        if nx.is_weakly_connected(g):
            # check ismorphic motifs
            if not any(nx.is_isomorphic(g, m) for m in motifs):
                motifs.append(g)
    
    # sort motif sequence based on edge number
    motifs.sort(key=lambda x: x.number_of_edges())
    return motifs

# generate the 13 distinct 3_node motifs
MOTIF_LIBRARY = get_all_3_node_motifs()

# 4. Check if a graph is ismorphic with which motif type in the motif_library

def motif_number(H):
    
    for idx, m in enumerate(MOTIF_LIBRARY):
        if nx.is_isomorphic(H, m):
            return idx + 1 # return corresponding moif number(1-13)
    return None

# 5. Count the motif frequency of 3_nodes subgraphs in graph G

def motif_spectrum(G):
   
    spectrum = np.zeros(13)
    nodes = list(G.nodes())
    
    # Sample all 3_nodes combinations in nodes from G
    for combo in combinations(nodes, 3):
        # Induced Subgraph
        sub_g = G.subgraph(combo)
        
        if nx.is_weakly_connected(sub_g):
            motif_type = motif_number(sub_g)
            if motif_type:
                spectrum[motif_type-1] += 1
                
    # count frequency
    total = np.sum(spectrum)
    frequency = spectrum / total if total > 0 else spectrum
    
    return spectrum


# Main Execution

## Load the data
current_dir = os.path.dirname(os.path.abspath(__file__))
file_path = os.path.join(current_dir, 'sample_neural_circuit.csv')
df = pd.read_csv(file_path)
df = df.apply(lambda x: x.str.strip()) # clear blank space in the dataframe

## Step 1
## Generate a NetworkX object representing the directed graph
## Use NetworkX to plot a network diagram of the graph.

G = nx.DiGraph()
for index, row in df.iterrows():
    G.add_edge(row['bodyId_pre'], row['bodyId_post'])

plt.figure(figsize=(8, 6))
pos = nx.spring_layout(G, seed=42)

nx.draw(G, pos,
        with_labels=True,
        node_color='lightgreen',
        node_size=1500,
        edge_color='gray',
        font_size=12,
        font_weight='bold',
        arrowsize=20,
        connectionstyle='arc3,rad=0.1')

plt.title("Network Diagram of Sample Neural Circuit")
plt.show()

## Step 2
## Plot histograms of the in-degree and out-degree distributions of the sample circuit

## get the distribution of in_degree and out_degree of our graph G
in_distribution, out_distribution = get_degree_distributions(G)

## plot the two degree distributions
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

plot_bar(in_distribution, "In-degree Distribution", "salmon", ax1)
plot_bar(out_distribution, "Out-degree Distribution", "skyblue", ax2)

plt.suptitle("Degree Distributions of the Sample Neural Circuit", fontsize=16)
plt.tight_layout(rect=[0, 0.03, 1, 0.95])
plt.show()


## Step 3

## Calculates the motif-frequency spectrum of a general directed graph
counts = motif_spectrum(G)

## Plot the motif-frequency spectrum of the sample circuit
plt.figure(figsize=(10, 6))
plt.bar(range(1, 14), counts, color='teal', edgecolor='black')
plt.title("Motif Frequency Spectrum (3-node)")
plt.xlabel("Motif ID (1-13)")
plt.ylabel("Frequency")
plt.xticks(range(1, 14))
plt.grid(axis='y', linestyle='--', alpha=0.7)
plt.show()

print("Motif Counts:", counts)

## Step 4
## Plot the in-degree and out-degree distributions histograms and the motif frequency spectrum 
## of a random graph with same number of nodes and edges as our sample circuit

## Extract Number of nodes N and Number of edges M of the sample circuit
N = G.number_of_nodes()  
M = G.number_of_edges()   

print(f"Sample_circuit_node_number={N}, Edge_number={M}")

## Generate a random graph with the same number of edges and vertices as the sample circuit
G_rand = nx.gnm_random_graph(N, M, directed=True, seed=42)

## get the distribution of in_degree and out_degree of the random graph
in_distribution_rand, out_distribution_rand = get_degree_distributions(G_rand)

## get motif frequency spectrum of the random graph
num_random_runs=50
all_rand_freqs = []
for i in range(num_random_runs):
    # 生成相同节点和边数的随机图
    G_rand = nx.gnm_random_graph(N, M, directed=True)
    rand_counts, rand_freqs = motif_spectrum(G_rand) #
    all_rand_freqs.append(rand_freqs)
    if (i+1) % 10 == 0: print(f"已完成 {i+1} 次随机模拟...")

# 计算随机组的统计量
all_rand_freqs = np.array(all_rand_freqs)
avg_rand_freqs = np.mean(all_rand_freqs, axis=0)
std_rand_freqs = np.std(all_rand_freqs, axis=0)

# plot
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

plot_bar(in_distribution_rand, "In-degree Distribution", "salmon", ax1)
plot_bar(out_distribution_rand, "Out-degree Distribution", "skyblue", ax2)

plt.suptitle("Degree Distributions and Motif-Frequency Spectrum of the Random Graph)", fontsize=16)
plt.tight_layout(rect=[0, 0.03, 1, 0.95])
plt.show()

plt.figure(figsize=(10, 6))
plt.bar(range(1, 14), avg_rand_freqs, color='gray', edgecolor='black')
plt.title("Random Graph Motif Frequency Spectrum")
plt.xlabel("Motif ID (1-13)")
plt.ylabel("Frequency")
plt.xticks(range(1, 14))
plt.grid(axis='y', linestyle='--', alpha=0.7)
plt.tight_layout()
plt.show()
