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

def plot_degree_distribution_log(dist_dict, title, color, ax):
    # dist_dict 是 Counter({度数: 节点数})
    total_nodes = sum(dist_dict.values())
    zero_degree_nodes = dist_dict.get(0, 0) #
    
    # 过滤掉 0 用于绘图
    degrees = np.array([d for d in dist_dict.keys() if d > 0])
    counts = np.array([dist_dict[d] for d in degrees])
    
    if len(degrees) > 0:
        ax.scatter(degrees, counts, color=color, alpha=0.6)
        ax.set_xscale('log')
        ax.set_yscale('log')
    
    # 在标题中标注 0 度节点的信息，展示你的严谨
    ax.set_title(f"{title}\n(0-deg nodes: {zero_degree_nodes}/{total_nodes})", fontsize=12)
    ax.set_xlabel('Degree (log)')
    ax.set_ylabel('Number of Nodes (log)')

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
    
    return spectrum, frequency


# Main Execution


# 创建保存结果的文件夹
output_dir = "ROI_vs_Null_Results"
if not os.path.exists(output_dir):
    os.makedirs(output_dir)

## 加载果蝇全脑数据
current_dir = os.path.dirname(os.path.abspath(__file__))
# 假设你的全脑数据文件名为 drosophila_full_brain.csv
file_path = os.path.join(current_dir, 'traced-roi-connections.csv') 
full_df = pd.read_csv(file_path)

# 清理空格并确认 ROI 列存在
full_df = full_df.apply(lambda x: x.astype(str).str.strip() if x.dtype == "object" else x)

# 1. 在读取 DataFrame 后，创建一列 'roi_base'
# 这里的逻辑是：把 (L), (R) 替换为空字符串，并去除多余的空格
# 如果你的数据里是 AL_L 或 AL_R，只需把 regex 改为 r'_[LR]$'
full_df['roi_base'] = full_df['roi'].str.replace(r'\([LR]\)', '', regex=True).str.strip()

# --- 配置区 ---
target_roi = "AME"  # 在这里手动输入你想分析的 ROI 名称
num_random_runs = 50  # 建议先跑 50-100 次，次数越多越准但越慢

# --- 1. 获取真实 ROI 数据 ---
# 假设 full_df 已经去掉了 (L)/(R) 后缀
roi_df = full_df[full_df['roi_base'] == target_roi]
G_real = nx.DiGraph()
for _, row in roi_df.iterrows():
    G_real.add_edge(row['bodyId_pre'], row['bodyId_post'])

N, M = G_real.number_of_nodes(), G_real.number_of_edges()
print(f"正在深度分析 {target_roi}: Nodes={N}, Edges={M}")

# --- 2. 计算真实 Motif 频谱 ---
real_counts, real_freqs = motif_spectrum(G_real) #

# --- 3. 生成 N 个随机图并收集数据 ---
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

# --- 4. 计算 Z-score ---
# 避免除以 0 (如果某 motif 在随机图中从未出现)
z_scores = [(real_freqs[i] - avg_rand_freqs[i]) / std_rand_freqs[i] 
            if std_rand_freqs[i] > 0 else 0 for i in range(13)]
print(z_scores)

# --- 5. 综合绘图 ---
fig, (ax1, ax2) = plt.subplots(2, 1, figsize=(12, 10))

# Plot A: 频率对比图
x = np.arange(1, 14)
ax1.bar(x - 0.2, real_freqs, width=0.4, label='Real Connectome', color='teal')
ax1.bar(x + 0.2, avg_rand_freqs, width=0.4, label='Random (Avg)', color='gray', alpha=0.6)
ax1.errorbar(x + 0.2, avg_rand_freqs, yerr=std_rand_freqs, fmt='none', ecolor='black', capsize=3)
ax1.set_title(f"Motif Frequency Comparison: {target_roi}")
ax1.set_ylabel("Frequency")
ax1.set_xticks(x)
ax1.legend()

# Plot B: Z-score 显著性图
# --- 优化 Z-score 绘图部分 ---

# 设置颜色逻辑：绝对值大于 2 为红色，否则为蓝色
colors = ['red' if abs(z) > 2 else 'skyblue' for z in z_scores]

# 绘制柱状图
bars = ax2.bar(x, z_scores, color=colors, edgecolor='black', alpha=0.8)

# 关键：设置对称对数坐标
# linthresh 控制线性缩放的范围，设为 2 可以让阈值线附近的刻度清晰可见
ax2.set_yscale('symlog', linthresh=2)

# 添加显著性阈值线
ax2.axhline(2, color='red', linestyle='--', alpha=0.6, label='Significance Threshold (|Z|>2)')
ax2.axhline(-2, color='red', linestyle='--', alpha=0.6)

# 在每个 bar 上方/下方添加数值标注
for bar, z in zip(bars, z_scores):
    height = bar.get_height()
    # 根据正负调整标注位置
    va = 'bottom' if z > 0 else 'top'
    # 格式化数值：如果很大则用整数，较小则保留一位小数
    label_text = f'{int(z)}' if abs(z) > 10 else f'{z:.1f}'
    
    ax2.text(bar.get_x() + bar.get_width()/2., height,
             label_text, ha='center', va=va, fontsize=9, fontweight='bold')

ax2.set_title(f"Motif Z-Scores (Log-Scaled Significance)", fontsize=14)
ax2.set_ylabel("Z-score (symlog)")
ax2.set_xticks(x)
ax2.grid(True, which="both", ls="-", alpha=0.1) # 添加网格线辅助观察
ax2.legend()
plt.show()

motif_filename = os.path.join(output_dir, f"{roi_name}_motif_spectrum_null.png")
plt.savefig(motif_filename)