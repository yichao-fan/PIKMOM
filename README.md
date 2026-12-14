# PIKMOM
PIKMOM is a pathway-informed multi-omics integration framework for cancer molecular subtyping.
It incorporates biological pathway topology into kernel construction and integrates heterogeneous omics data via unsupervised multiple kernel learning (sparse-UMKL).

## Overview
For mRNA and DNA methylation profiles, pathway-induced diffusion kernels are built using gene interaction networks. The graph Laplacian captures pathway topology, and diffusion kernels are computed to encode gene–gene relationships within each pathway. For miRNA data, a sample affinity kernel is constructed based on pairwise Euclidean distances.

All pathway-derived kernels and the miRNA affinity kernel are fused by sparse-UMKL to produce a single integrated kernel. The optimal cluster number is estimated using the CIMLR framework, and K-means clustering is applied on the fused kernel to assign cancer molecular subtypes.

## Installation
Required R packages:
```r
install.packages(c("igraph", "SNFtool", "quadprog", "devtools", "Matrix"))
# Install CIMLR from GitHub
devtools::install_github("danro9685/CIMLR", ref = "R")
