import pandas as pd
import networkx as nx
import random
import pickle
import argparse
import os

# Example run code
# python cur_workflow.py \
# --nets_path ~/lab/prioritization/multinetworks/network_dict.pkl \
# --RD_names 'CysticFibrosis' \
# --genes_path ../../data/diseases_data/cystic_fibrosis.csv \
# --restart_prob 0.5 \
# --combine_method topnets_average \
# --output_path ./test \
# --rank_option degree_score

KCs_dict = {
    "cocitation": ["textminingSTRING_HGNCnets.txt"],
    "coessentiality": ["geneticBIOGRID_HGNCnets.txt", "geneticCRISPRw_HGNCnets.txt", "fitnessRNAIEXT_HGNCnets.txt", 
                       "fitnessAVANAAEXT_HGNCnets.txt", "coessentAVANAwEXT_HGNCnets.txt"], 
    "coexpression": ["coexpressionCOXPRESdbEXT_HGNCnets.txt", "coexpressionSTRING_HGNCnets.txt", "coregulationPROTEOMEHD_HGNCnets.txt"],
    "colocalization": ["localizationGOCC_HGNCnets.txt", "localizationTHULMAP_HGNCnets.txt"],
    "complexes": ["complexHuMAP_HGNCnets.txt", "complexCORUM_HGNCnets.txt"],
    "drug_sharing": ["drugDGIDB_HGNCnets.txt"],
    "function": ["functionGOBP_HGNCnets.txt", "functionGOMF_HGNCnets.txt"],
    "genomic_localization": ["coocurrenceSTRING_HGNCnets.txt", "fusionSTRING_HGNCnets.txt", "neighborhoodSTRING_HGNCnets.txt"],
    "mouse": ["phenotypeMGI_HGNCnets.txt"],
    "pathways": ["pathwayREACTOME_HGNCnets.txt", "pathwayREACTOMEFI_HGNCnets.txt", "databaseSTRING_HGNCnets.txt"],
    "phenotype": ["phenotypeHPO_HGNCnets.txt", "phenotypeHPOext_HGNCnets.txt"],
    "ppi": ["experimentalSTRING_HGNCnets.txt", "physicalBIOGRID_HGNCnets.txt", "physicalHIunion_HGNCnets.txt", "physicalHuRI_HGNCnets.txt"],
    "regulation": ["regulonREGNETWORK_HGNCnets.txt", "tfregulonDOROTHEAf_HGNCnets.txt", "tfregulonTRANSFAC_HGNCnets.txt", 
                   "tfregulonTTRUST_HGNCnets.txt"]}
    
def read_ppi_network(file_path):
    df = pd.read_csv(file_path, sep = "\t")
    df.columns =  ["protein1", "protein2", "weight"]
    return df

def create_ppi_network(ppi_edges):
    g = nx.from_pandas_edgelist(ppi_edges, source = "protein1", target = "protein2", edge_attr = "weight")
    return g

# evaluate train_genes' density in each network G
def density_metrics(G, train_gene):
    
    gene_set = [gene for gene in train_gene if gene in G.nodes]
    subgraph = G.subgraph(gene_set)
    
    results = {}
    # If the subgraph is empty, set all metrics to 0
    if len(subgraph.nodes) == 0:
        results['closeness_centrality'] = 0
        results['density'] = 0
        results['clustering_coefficient'] = 0
        results['degree'] = 0
    else:
        # 1. Closeness Centrality (weighted)
        closeness = nx.closeness_centrality(subgraph, distance='weight')
        avg_closeness = sum(closeness.values()) / len(closeness)
        results['closeness_centrality'] = avg_closeness

        # 2. Density
        density = nx.density(subgraph)
        results['density'] = density

        # 3. Clustering Coefficient
        clustering = nx.clustering(subgraph, weight='weight')
        avg_clustering = sum(clustering.values()) / len(clustering)
        results['clustering_coefficient'] = avg_clustering

        # 4. Average Degree
        degrees = [degree for node, degree in subgraph.degree(weight='weight')]
        avg_degree = sum(degrees) / len(degrees)
        results['degree'] = avg_degree

    return results


def density_bestnet_selection(network_dict, nets, train_genes):
    res = []
    for net in nets:
        G = network_dict[net]
        metrics = density_metrics(G, train_genes)
        metrics['network'] = net
        res.append(metrics)

    res_df = pd.DataFrame(res)
    res_df.set_index('network', inplace=True)

    density_bestnets = {}

    for metric in res_df.columns:
        density_bestnets[metric] = {}
        density_bestnets[f"{metric}_score"] = {}

        for category, networks in KCs_dict.items():
            category_df = res_df.loc[res_df.index.intersection(networks)]

            if category_df.empty:
                density_bestnets[metric][category] = None
                density_bestnets[f"{metric}_score"][category] = None
                continue

            if category_df[metric].isna().all():
                # Handle case where all values are NaN
                best_network = None
                best_score = None
            elif (category_df[metric] == 0).all():
                # Handle case where all values are 0
                best_network = category_df.index[0]  # Select the first network in the category
                best_score = 0
            else:
                if metric in ['relative_density', 'degree']:
                    best_network = category_df[metric].idxmax()
                    best_score = category_df.loc[best_network, metric]
                else:
                    best_network = category_df[metric].idxmin()
                    best_score = category_df.loc[best_network, metric]

            density_bestnets[metric][category] = best_network
            density_bestnets[f"{metric}_score"][category] = best_score

    density_bestnets = pd.DataFrame(density_bestnets)
    
    return density_bestnets


def variation4(RD_names, genes_path, network_dict_path, restart_prob, combine_method, output_path, rank_option='degree_score'):
    
    random.seed(123)
    
    # load network dict (net name: networkx object)
    expanded_path = os.path.expanduser(network_dict_path)
    with open(expanded_path, 'rb') as f:
        network_dict = pickle.load(f)
    nets = list(network_dict.keys())
    
    # Step 1: partition seed genes into 3 subsets
    RDgenes = list(pd.read_csv(genes_path)['Gene'])
    random.shuffle(RDgenes)
    subset_size = len(RDgenes) // 3
    subsets = [
        RDgenes[:subset_size],
        RDgenes[subset_size:2*subset_size],
        RDgenes[2*subset_size:]
    ]

    avg_ranks = []
    best_top100_score = -1 
    topN_scores = {f'top{i*100}': 0 for i in range(1, 11)}  

    for si in subsets:
        # Step 2: for each subset si, pick best network based on degree
        non_si = [gene for gene in RDgenes if gene not in si] # train with two subsets 
        best_nets = density_bestnet_selection(network_dict, nets, non_si)
        top5_nets = best_nets.nlargest(5, rank_option).index.tolist()  # top 5 nets by rank_option

        # Step 3: pagerank on the best network per KC
        pagerank_results = {}
        for kc, row in best_nets.iterrows():
            best_network_file = row['degree']  
            
            # [MODIFIED] retrive from precomputed dict
            G = network_dict[best_network_file]  
            pr = nx.pagerank(G, alpha=restart_prob, personalization={node: 1 for node in non_si}, weight='combined_score')
            pagerank_results[kc] = pr

        # Combine ranks from pagerank_results
        pagerank_df = pd.DataFrame(pagerank_results).T  # Transpose so KCs are rows 
        if combine_method == "topnets_average":
            top5_kcs_pagerank = pagerank_df.loc[top5_nets]
            avg_rank = top5_kcs_pagerank.mean(axis=0)
            
        elif combine_method == "weighted_average":
            degree_scores = best_nets['degree_score']
            weights = degree_scores / degree_scores.sum()
            avg_rank = (pagerank_df.T * weights).sum(axis=1)

        # add rank column
        avg_ranks.append(avg_rank) 
        sorted_pagerank = pd.DataFrame(avg_rank).sort_values(by=0, ascending=False)
        sorted_pagerank['rank'] = range(1, len(sorted_pagerank) + 1)

        # performance evaluation on test genes (si)
        existing_testgenes = [gene for gene in si if gene in sorted_pagerank.index]
        a = sorted_pagerank.loc[existing_testgenes]
        
        # Calculate scores for top10, top20, ..., top100
        for i in range(1, 11): 
            topN = (a['rank'] <= i * 100).sum() / len(existing_testgenes)
            topN_scores[f'top{i*100}'] = max(topN_scores[f'top{i*100}'], topN)        
            
        # Track the best results based on top100 score
        top100 = topN_scores['top100']
        if top100 > best_top100_score:
            best_top100_score = top100
            best_results = {
                'top100': topN_scores['top100'],
                'top200': topN_scores['top200'],
                'top300': topN_scores['top300'],
                'top400': topN_scores['top400'],
                'top500': topN_scores['top500'],
                'top600': topN_scores['top600'],
                'top700': topN_scores['top700'],
                'top800': topN_scores['top800'],
                'top900': topN_scores['top900'],
                'top1000': topN_scores['top1000'],
                'sorted_pagerank': sorted_pagerank
            }
            
    os.makedirs(output_path, exist_ok=True)

    # Save final results
    final_rank = best_results['sorted_pagerank']
    final_rank.to_csv(
        os.path.join(output_path, f'final_rank_{RD_names}_{restart_prob}_{combine_method}_{rank_option}.csv'), sep=','
    )

    score_df = pd.DataFrame({
        'metric': list(topN_scores.keys()),
        'value': list(topN_scores.values())
    }).set_index('metric')
    score_df.to_csv(
        os.path.join(output_path, f'scores_{RD_names}_{restart_prob}_{combine_method}_{rank_option}.csv'), sep=','
    )
    
    return final_rank, score_df

def main():
    parser = argparse.ArgumentParser(description="Run variation4 function for gene prioritization.")
    parser.add_argument('--RD_names', type=str, required=True, help='Name of the rare disease.')
    parser.add_argument('--genes_path', type=str, required=True, help='Path to the genes CSV file.')
    parser.add_argument('--nets_path', type=str, required=True, help='Path to the networkx nets dictionary.')
    parser.add_argument('--restart_prob', type=float, required=True, help='Restart probability for PageRank.')
    parser.add_argument('--combine_method', type=str, choices=['topnets_average', 'weighted_average'], required=True, help='Method to combine results.')
    parser.add_argument('--output_path', type=str, required=True, help='Path to save output results.')
    parser.add_argument('--rank_option', type=str, default='degree_score', help='Ranking option for network selection.')
    args = parser.parse_args()
 

    # Run the variation4 function
    final_rank, score_df = variation4(
        RD_names=args.RD_names,
        genes_path=args.genes_path,
        network_dict_path=args.nets_path,
        restart_prob=args.restart_prob,
        combine_method=args.combine_method,
        output_path=args.output_path, 
        rank_option=args.rank_option
    )

    print("Finished Running!")

if __name__ == '__main__':
    main()
