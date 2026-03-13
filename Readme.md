# Neural Motif Analysis & Visualization Tool

## 1. Overall Aim
The goal of this project is to provide an easy-to-use pipeline for analyzing the structure of directed graphs, such as neural circuits. It allows researchers to:
1.  **Visualize Degree Distributions** to identify network hubs.
2.  **Extract Motif Frequency Spectrum** to understand the functional "building blocks" of the network.
3.  **Compare against Random Graphs** to verify if the observed patterns are statistically significant.

This tool is designed to be **plug-and-play**: you can easily replace the sample data with your own graph data and generate the same analysis plots instantly.


## 2. Quick Start

### Prerequisites
Ensure you have Python 3.x installed along with the following libraries:
**networkx**: For graph theory and isomorphism algorithms.
**pandas**: For data handling and CSV parsing.
**matplotlib**: For high-quality visualizations.
**numpy**: For numerical operations and frequency calculations.
```bash
pip install networkx pandas matplotlib numpy

```

## 3. Key Functions

### get_degree_distributions(G)
Description: Calculates how many edges enter (In-degree) and leave (Out-degree) each node.
Output: Returns two frequency dictionaries. It ensures that the visualization accounts for degrees with zero occurrences by using continuous range mapping.

### get_all_3_node_motifs()
Description: Dynamically generates the 13 standard and distinct types of 3-node connected directed motifs.
Logic: It uses Binary Enumeration (bitmasking) to iterate through all $2^6 = 64$ possible edge combinations between 3 nodes, filters for weak connectivity, and removes duplicates using isomorphism checks.

### motif_number(H)
Description: Matches a given 3-node subgraph H against the 13 standard templates.
Return: An integer (1–13) representing the Motif ID in the templates that the sample subgraph is isomorphic to, or None if the subgraph is not connected.

### motif_spectrum(G)
Description: Scans the entire network G to build a frequency profile of its motifs.
Method: Uses itertools.combinations to exhaustively sample all 3-nodes subgraphs in G and calculates the normalized frequency of each identified motif.

## 4. Execution

### Step 1
To analyze your own graph, simply prepare a CSV file with two columns representing the connections:
**bodyId_pre**,**bodyId_post**
     Node_A,     Node_B
     Node_A,     Node_C

### Step 2
Place your data file in the same directory as the script (the project folder).
Change the filename in the script: ``` df = pd.read_csv('your_own_data.csv') ```

### Step 3
Run the script, and it will automatically generate histograms for degree distributions and a bar chart for the Motif Frequency Spectrum for your own graph, and for a random graph with same number of nodes and edges as your graph.


## 6. Verification

You can verify the execution by checking the console output, and the figure output. For the provided sample data, the script should identify 7 nodes and 13 edges, and produce two degree distribution histograms, and a frequency spectrum where Motif ID 1-13 are categorized and plotted.