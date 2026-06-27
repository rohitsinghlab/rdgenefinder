# Example run code
# python /hpc/home/ql165/projects/gene_network/network_data/run_pagerank.py \
#     -i '/hpc/home/ql165/projects/gene_network/SEACells/result/cf/net/topn/500/symbol/edges_*_symbol.csv' \
#     -g '/hpc/home/ql165/projects/gene_network/dataset/cystic_fibrosis/cystic_fibrosis.csv' \
#     -n 'CysticFibrosis' \
#     -o '/hpc/home/ql165/projects/gene_network/SEACells/result/cf/net/pagerank/top_500'

import pandas as pd
import networkx as nx
import random
from scipy.stats import hypergeom
import os
import numpy as np
import glob
import argparse
import re

def personalized_pagerank_analysis(network_csv_path, rd_gene_path, rd_name, output_dir, topn_value, restart_prob=0.7):

    perf_metrics_dir = os.path.join(output_dir, "performance_metrics")
    gene_ranking_dir = os.path.join(output_dir, "candidate_gene_ranking")
    os.makedirs(perf_metrics_dir, exist_ok=True)
    os.makedirs(gene_ranking_dir, exist_ok=True)

    dthre_match = re.search(r'dthre(\d\.\d+)', network_csv_path)
    dthre_val = dthre_match.group(1) if dthre_match else "unknown"

    print(f"\n--- Processing: {os.path.basename(network_csv_path)} ---")
    df = pd.read_csv(network_csv_path, sep="\t", header=None, names=["geneA", "geneB", "weight"])
    df['geneA'] = df['geneA'].astype(str).str.strip().str.upper()
    df['geneB'] = df['geneB'].astype(str).str.strip().str.upper()
    df = df[np.isfinite(df['weight'])]
    df['weight'] = df['weight'].abs()

    G = nx.from_pandas_edgelist(df, 'geneA', 'geneB', edge_attr='weight', create_using=nx.Graph())
    print(f"Loaded network: {G.number_of_nodes()} nodes, {G.number_of_edges()} edges.")

    input_rd_genes = list(pd.read_csv(rd_gene_path)['Gene'].astype(str).str.strip().str.upper())
    rd_genes_in_graph = set(g for g in input_rd_genes if g in G)
    print(f"{len(rd_genes_in_graph)} of {len(input_rd_genes)} RD genes are in the network.")

    # 3-Fold CV
    shuffled_genes = list(rd_genes_in_graph)
    random.seed(456)
    random.shuffle(shuffled_genes)
    subsets = np.array_split(shuffled_genes, 3)
    all_fold_results = []
    top_n_values = range(100, 1100, 100)
    print("\n--- Starting 3-Fold Cross-Validation ---")
    for i in range(3):
        test_genes = set(subsets[i])
        train_genes = rd_genes_in_graph - test_genes
        personalization = {node: (1.0 if node in train_genes else 0.0) for node in G.nodes()}
        pr = nx.pagerank(G, alpha=restart_prob, personalization=personalization, weight='weight', max_iter=1000, tol=1e-6)
        pr_df = pd.DataFrame.from_dict(pr, orient='index', columns=['pagerank'])
        candidate_genes_df = pr_df.drop(index=train_genes, errors='ignore')
        candidate_genes_df = candidate_genes_df.sort_values(by='pagerank', ascending=False)
        candidate_genes_df['rank'] = range(1, len(candidate_genes_df) + 1)
        test_ranks = candidate_genes_df.loc[list(test_genes)]
        fold_metrics = {}
        M, n = len(candidate_genes_df), len(test_genes)
        print(f"Fold {i+1}: Found {n} test gene(s) among {M} candidate genes.")
        
        for N in top_n_values:
            hits = (test_ranks['rank'] <= N).sum()
            recall = hits / n if n > 0 else 0
            pval = hypergeom.sf(hits - 1, M, n, N) if n > 0 else 1.0
            fold_metrics[f'top{N}_recall'] = recall
            fold_metrics[f'top{N}_pval'] = pval
        all_fold_results.append(fold_metrics)
        print(f"Fold {i+1} Top-100 Recall: {fold_metrics.get('top100_recall', 0):.3f}")

    results_df = pd.DataFrame(all_fold_results)
    combined_metrics = {}
    for N in top_n_values:
        recall_col = f'top{N}_recall'
        pval_col = f'top{N}_pval'
        combined_metrics[f'top{N}'] = {
            'Mean_Recall': results_df[recall_col].mean(),
            'Std_Recall': results_df[recall_col].std(),
            'Mean_P_Value': results_df[pval_col].mean()
        }
    performance_df = pd.DataFrame.from_dict(combined_metrics, orient='index')

    performance_path = os.path.join(perf_metrics_dir, f"{rd_name}_topn{topn_value}_dthre{dthre_val}_cv_pm.csv")
    performance_df.to_csv(performance_path)
    
    print("\n--- Cross-Validation Analysis Complete ---")
    print(f"Saved performance metrics to: {performance_path}")

    print("\n--- Generating Final Gene Rankings (Training on All Known Genes) ---")
    final_personalization = {node: (1.0 if node in rd_genes_in_graph else 0.0) for node in G.nodes()}
    final_pr = nx.pagerank(G, alpha=restart_prob, personalization=final_personalization, weight='weight')
    final_pr_df = pd.DataFrame.from_dict(final_pr, orient='index', columns=['pagerank_score'])
    final_candidates_df = final_pr_df.drop(index=list(rd_genes_in_graph), errors='ignore')
    final_candidates_df.sort_values(by='pagerank_score', ascending=False, inplace=True)
    final_candidates_df['rank'] = range(1, len(final_candidates_df) + 1)
    
    rankings_path = os.path.join(gene_ranking_dir, f"{rd_name}_topn{topn_value}_dthre{dthre_val}_final_gr.csv")
    final_candidates_df.to_csv(rankings_path)
    print(f"Saved final candidate gene rankings to: {rankings_path}")


def main():
    parser = argparse.ArgumentParser(description="Run Personalized PageRank Analysis on multiple gene network files.")
    parser.add_argument("-i", "--input", required=True, dest="input_pattern",
                        help="Glob pattern for input network CSV files (e.g., 'path/to/files/*_symbol.csv').")
    parser.add_argument("-g", "--genes", required=True, dest="rd_gene_path",
                        help="Path to the rare disease gene list CSV file.")
    parser.add_argument("-n", "--name", required=True, dest="rd_name",
                        help="Name of the rare disease (e.g., 'CysticFibrosis').")
    parser.add_argument("-o", "--output", required=True, dest="output_base_dir",
                        help="Base directory to save output. Subfolders for metrics and rankings will be created here.")
    
    args = parser.parse_args()
    input_files = glob.glob(args.input_pattern)

    if not input_files:
        print(f"No files found for pattern: {args.input_pattern}")
        return

    print(f"Found {len(input_files)} files to process.")

    for f in input_files:
        try:
            parts = f.split(os.sep)
            net_index = parts.index('net')
            topn_value = parts[net_index + 2]
            
            output_dir = args.output_base_dir

            personalized_pagerank_analysis(
                network_csv_path=f,
                rd_gene_path=args.rd_gene_path,
                rd_name=args.rd_name,
                output_dir=output_dir,
                topn_value=topn_value
            )
        except (ValueError, IndexError) as e:
            print(f"Could not determine `topn` value from path for {f}. Please check the directory structure. Error: {e}")
            print("Expected structure: .../net/topn/<number>/<filename>")

if __name__ == "__main__":
    main()
