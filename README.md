# RDGeneFinder

**Multi-network, topology-guided gene prioritization for rare diseases.**

RDGeneFinder ranks genes by their functional proximity to a set of known
disease ("seed") genes by integrating many complementary biological networks —
protein–protein interaction, co-expression, pathway, phenotype, mouse-model,
protein-complex, and regulatory networks, among others. It is the
gene-prioritization engine developed as part of a computational effort to map
the molecular architecture of **Prader–Willi syndrome (PWS)** and to nominate
candidate targets and repurposable drugs for the disease.

The method extends and accelerates the state-of-the-art multi-network approach
[GLOWgenes](https://pubmed.ncbi.nlm.nih.gov/36675175/). GLOWgenes selects one
representative network per knowledge category using an expensive cross-validation
search; RDGeneFinder replaces that step with a fast, topology-based selector
(**PickNet**) that scores each candidate network by how tightly the seed genes
are connected within it, in a single pass and with no held-out evaluation.
Running GLOWgenes' integration on PickNet-selected networks (the configuration we
call **GLOWgenes++**) reproduces GLOWgenes' prioritization accuracy while cutting
runtime by roughly 1.5–3.8×, making it practical to re-run the analysis
interactively as new data and queries arrive.

## Why this matters for PWS

PWS is driven by a network of genes that extends well beyond the chromosome
15q11–q13 region affected in the disorder. Starting from known PWS genes as
anchors, this framework was used to build a genome-wide, mechanism-anchored map of
PWS-relevant genes — concentrated in exactly the pathways that underlie the
hallmark metabolic, hormonal, and hyperphagia phenotypes of PWS (insulin/IGF
signaling, glucose transport, adipokine and neuropeptide regulation, and
hypothalamic neuroendocrine signaling). That prioritized gene map in turn feeds a
downstream drug-repurposing and virtual-screening pipeline.

## What's in this repository

This repository contains the gene-prioritization code. It covers two entry
points — multi-network integration over curated networks, and personalized
PageRank over a single-cell co-expression network — together with the
single-cell preprocessing needed to build that co-expression network.

| File | Purpose |
| --- | --- |
| `RDGeneFinder.py` | Core multi-network prioritization. Defines the 33 networks across 13 knowledge categories (KCs), performs topology-based per-KC network selection (PickNet), runs personalized PageRank / random-walk-with-restart (RWR) per selected network, and combines the per-KC rankings (top-nets average or weighted average) into a final genome-wide ranking with cross-validated recall scores. |
| `run_pagerank.py` | Stand-alone personalized PageRank with 3-fold cross-validation over one or more single-cell co-expression networks; reports top-N recall, hypergeometric p-values, and a final candidate-gene ranking. |
| `sclink_cor.R` | Computes gene–gene co-expression (correlation) from single-cell RNA-seq (`.h5ad`) using [scLink](https://pubmed.ncbi.nlm.nih.gov/34252628/), restricted to / anchored on a rare-disease gene list. |
| `sclink_net.R` | Builds a sparse co-expression **network** (edge list / graph) from the scLink output for use by `run_pagerank.py`. |
| `SEACells.ipynb` | Single-cell preprocessing: aggregates cells into metacells with [SEACells](https://github.com/dpeerlab/SEACells) to denoise sparse single-cell data before co-expression estimation. |
| `LICENSE` | MIT License. |

### Pipeline at a glance

```
single-cell .h5ad ──SEACells.ipynb──▶ metacells
       └──sclink_cor.R──▶ gene–gene correlation ──sclink_net.R──▶ co-expression network
                                                                        │
curated multi-network corpus ─────────────┐                            │
       │                                   ▼                            ▼
       └──▶ RDGeneFinder.py (PickNet selection + RWR) ⇄ run_pagerank.py (RWR + CV)
                                   │
                                   ▼
                    prioritized genome-wide gene ranking
```

## Usage

Multi-network prioritization (GLOWgenes++):

```bash
python RDGeneFinder.py \
    --nets_path     /path/to/network_dict.pkl \
    --RD_names      'PraderWilli' \
    --genes_path    /path/to/seed_genes.csv \
    --restart_prob  0.5 \
    --combine_method topnets_average \
    --rank_option   degree_score \
    --output_path   ./results
```

Personalized PageRank over a single-cell co-expression network:

```bash
python run_pagerank.py \
    -i '/path/to/net/topn/500/edges_*_symbol.csv' \
    -g '/path/to/seed_genes.csv' \
    -n 'PraderWilli' \
    -o '/path/to/output'
```

The seed-gene CSV is expected to have a `Gene` column. `network_dict.pkl` is a
pickled dictionary mapping each network's filename to a `networkx` graph.

### Requirements

- **Python:** `pandas`, `numpy`, `networkx`, `scipy`, and (for `SEACells.ipynb`)
  `scanpy` and `SEACells`.
- **R:** `optparse`, `anndata`, `Matrix`, `scLink`, `igraph`.

## Resources (forthcoming)

We are releasing the project's PWS-specific resources here as they are finalized.
The links below will be populated shortly:

- **Prioritized PWS gene lists** — the genome-wide catalog of ~88 candidate
  PWS-relevant genes beyond the 15q11–q13 locus, annotated with
  biological-process, molecular-function, pathway, and disease-association
  enrichment. *(coming soon — link)*
- **Reverse-signature drug-search web app** — an interactive Streamlit
  application for searching perturbation atlases (LINCS L1000 and Tahoe-100M) for
  compounds predicted to reverse the PWS molecular signature. *(coming soon —
  link)*
- **Drug–target interaction predictions** — ranked predictions for PWS-relevant
  targets from the screening pipeline. *(coming soon — link)*

⚠️ Any drug predictions released here are **computational hypotheses** intended as
starting points for laboratory validation, not treatments or medical advice.

## Citing / acknowledgments

This work was supported by the **Foundation for Prader-Willi Research (FPWR)**
grant *"Revealing the Molecular Architecture of PWS through Large Language Models
for Targeted Drug Repurposing"* (Award ID 1327836), PI **Rohit Singh**, Duke
University School of Medicine
([ORCID 0000-0002-4084-7340](https://orcid.org/0000-0002-4084-7340)).

RDGeneFinder builds on and extends GLOWgenes (Cubuk et al.,
[PMID 36675175](https://pubmed.ncbi.nlm.nih.gov/36675175/)) and uses scLink
([PMID 34252628](https://pubmed.ncbi.nlm.nih.gov/34252628/)) and SEACells.

A manuscript describing the framework is in preparation. Until then, please cite
this repository.

## License

[MIT](LICENSE) © 2025 rohitsinghlab
