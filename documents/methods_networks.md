# Methods: multilayer networks, topology and figures (draft)

Draft of the Methods from the SGCCA stable features to Figure 1, Table 1 and Supplementary Figure S3. Everything
below runs in the Snakemake workflow of this repository (`workflow/Snakefile`); parameters are in
`config/config.yaml`. Items marked **[check]** must be confirmed before submission.

---

### Multilayer network inference

For each condition the stable features selected by SGCCA in the three layers were joined into a single matrix with the same samples, so that relations within and between layers were inferred together. Mutual information networks were built with ARACNe-AP [cita]. Every feature, of any layer, was set as a regulator, so that all pairs of features were tested. The mutual information threshold was estimated for each condition at p = 10⁻⁸ (it depends on the number of samples), and 200 bootstrap networks were inferred per condition (seeds 1–200), each with data processing inequality (DPI) pruning. The bootstraps were consolidated into one network per condition, keeping the edges that appeared in more bootstraps than expected by chance.

Edges between two CpG sites were removed to keep relations between omics and avoid the dense co-methylation blocks. Each edge was labelled by the layers of its two ends (CpG–RNA, CpG–miRNA, RNA–RNA, RNA–miRNA, miRNA–miRNA). Ensembl gene IDs were mapped to gene symbols with org.Hs.eg.db
(3.22.0); IDs without a symbol kept their Ensembl ID. Only nodes with at least one edge were analysed.

### Network topology

Topology was computed with igraph [cita] in R (4.5.3), on unweighted, undirected networks, at three levels.

*Whole network and RNA layer (Table 1).* For the whole network and for the subgraph of RNA–RNA edges we computed the number of nodes and edges, density, connected components, median and maximum degree, global clustering coefficient (transitivity), degree assortativity, mean shortest path (over connected pairs) and diameter, and the maximum k-core.

*Between layers (Figure 1c, d).* For every pair of layers (and within each layer) we computed the density of edges as the number of edges divided by the number of possible pairs among the nodes with at least one edge (n₁ × n₂ between two layers; n(n − 1)/2 within one). The mean shortest path between two layers was the mean of the shortest
path lengths over all pairs of distinct nodes, one from each layer.

*Nodes (Figure 1e, f; Supplementary Figure S3a).* For each node we computed its degree, its number of neighbours in each layer, betweenness centrality (normalized), PageRank (damping factor 0.85; [cita]) and its participation across layers, P = 1 − Σℓ (kℓ / k)², where kℓ is the number of neighbours in layer ℓ and k the degree (Guimerà and Amaral, 2005). P is 0 when all the neighbours of a node are in one layer and at most 2/3 when they are evenly split across the three layers. P measures how evenly a node's neighbours are spread across layers, not the share of its edges that leave its own layer: a CpG, which has no CpG–CpG edges, has P = 0 when all its neighbours are in one other layer (always the case for a CpG with a single neighbour), and at most 1/2 when its neighbours are split evenly between genes and miRNAs. The ten nodes with the highest betweenness in each network were called bridges, and the five nodes with the highest PageRank in each layer, hubs. The degree distribution of each layer is shown as the complementary cumulative distribution, the fraction of nodes with degree ≥ k.

*Communities (Figure 1g; Table 1).* Communities were detected with the Leiden algorithm (Traag et al., 2019; objective function modularity, resolution 1, iterated until the partition stopped changing, seed 2026) in the whole network and in the RNA layer, and numbered by size.

### Null model

To test whether the structure of each network differed from that expected by its degrees alone, we generated 1,000 random networks per condition with the same nodes, the same number of edges of each type and the same degree of every node within each edge type. Each edge type was rewired separately with degree-preserving edge switching (igraph `sample_degseq`, method "edge.switching.simple"; Maslov and Sneppen, 2002): edges within one layer as an undirected graph, and edges between two layers as a directed graph from one layer to the other, so that every random edge kept the layers of its type and no CpG–CpG edge appeared. For each random network we computed the global clustering coefficient, degree assortativity, mean shortest path and Leiden modularity (same settings as above). Each observed value was compared with the random ones as a z-score, (observed − mean) / s.d., and an empirical two-sided p-value, (number of random networks at least as far from the random mean as the observed one + 1) /(1,000 + 1) (Supplementary Figure S3c).

### Functional enrichment of the communities

The genes (RNA layer) of each Leiden community with at least 10 genes with an Entrez ID were tested for over-representation of Gene Ontology biological processes with clusterProfiler (4.18.4; Wu et al., 2021; `compareCluster` with `enrichGO`), with Benjamini–Hochberg adjusted p < 0.05 and all genes annotated in GO as background. CpG sites and miRNAs were not mapped to genes, to avoid the bias of the 450k array towards genes with many probes. **[check: final background; the H1 analysis uses the 15,045 RNA-seq genes]**

### Figures and software

Figures were drawn with ggplot2 (4.0.3), patchwork (1.3.2) and ggrepel (0.9.8). Network layouts used the
Fruchterman–Reingold algorithm (igraph; seed 1). The workflow was run with Snakemake (9.27.1; Mölder et al., 2021),
with one conda environment per step (`workflow/envs/`), so that every result can be reproduced from the SGCCA tables.

---

### References to add **[check every reference]**

- Brin S, Page L (1998). The anatomy of a large-scale hypertextual Web search engine. *Comput Netw ISDN Syst* 30:107–117.
- Csárdi G, Nepusz T (2006). The igraph software package for complex network research. *InterJournal Complex Systems* 1695.
- Fruchterman TMJ, Reingold EM (1991). Graph drawing by force-directed placement. *Softw Pract Exp* 21:1129–1164.
- Guimerà R, Amaral LAN (2005). Functional cartography of complex metabolic networks. *Nature* 433:895–900.
- Lachmann A, Giorgi FM, Lopez G, Califano A (2016). ARACNe-AP: gene network reverse engineering through adaptive partitioning inference of mutual information. *Bioinformatics* 32:2233–2235.
- Maslov S, Sneppen K (2002). Specificity and stability in topology of protein networks. *Science* 296:910–913.
- Mölder F, et al. (2021). Sustainable data analysis with Snakemake. *F1000Research* 10:33.
- Ochoa S, et al. (2021). *Front Genet* 12:617512.
- Ochoa S, et al. (2023). *Front Genet* 13:1078609.
- Traag VA, Waltman L, van Eck NJ (2019). From Louvain to Leiden: guaranteeing well-connected communities. *Sci Rep* 9:5233.
- Wu T, et al. (2021). clusterProfiler 4.0: a universal enrichment tool for interpreting omics data. *The Innovation* 2:100141.
