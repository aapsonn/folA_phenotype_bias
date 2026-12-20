# Author: Andrei Papkou (aapsonn@gmail.com)
# Step 1. Genotype landscape and metadata.
# From the DHFR fitness data and the genotype graph of Papkou et al. 2023 (Zenodo 13837982):
#   in_data/fitness_data_wt.csv           fitness of all genotypes (incl. wild type)
#   in_data/graph_largest_component.rds   directed single-nucleotide graph (largest component)
# Writes out_data/00.make_network/* and out_data/03.compare_aa_langscape_de/graph_nuc.rds (D/E genotype landscape).
# Code from 00.make_network/01.script.ipynb and 05.analyse_sets/01.synonymous_set.ipynb.
# Run from the repository root:  Rscript scripts/01.landscape/01.make_landscape.R

options(warn = -1)
suppressMessages({
    library(Biostrings)
    library(tidyverse)
    library(igraph)
    library(data.table)
})
suppressMessages({
    source("lib/import_networks.R")
    source("lib/analyse_networks.R")
})

out_path <- "out_data/00.make_network"
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

threshold <- get_threshold()

# library metadata (all genotypes); fitness below the threshold set to the threshold
lib_metadata <- read.csv("in_data/fitness_data_wt.csv", stringsAsFactors = FALSE) %>%
    mutate(Treatment = "M9+TMP") %>%   # selection condition of the fitness data (same for all genotypes)
    mutate(Fitness = ifelse(m > threshold, m, threshold)) %>%
    mutate(aa = paste(aa1, aa2, aa3, sep = ""))
saveRDS(lib_metadata, sprintf("%s/lib_metadata.RDS", out_path))

# genotypes with D/E at position 27 and no stop codon
lib_metadata_de <- get_lib_data() %>% filter(aa2 %in% c("D", "E")) %>%
    filter(aa1 != "*") %>%
    filter(aa3 != "*")
saveRDS(lib_metadata_de, sprintf("%s/lib_metadata_de.RDS", out_path))

# genotype graph: add amino acid sequence and synonymous / nonsynonymous label of each edge
mygraph <- upgrade_graph(readRDS("in_data/graph_largest_component.rds"))
V(mygraph)$aa <- paste(V(mygraph)$aa1, V(mygraph)$aa2, V(mygraph)$aa3, sep = "")
V(mygraph)$Treatment <- "M9+TMP"
ends_m <- ends(mygraph, E(mygraph))
E(mygraph)$aa_from <- V(mygraph)$aa[match(ends_m[, 1], V(mygraph)$name)]
E(mygraph)$aa_to   <- V(mygraph)$aa[match(ends_m[, 2], V(mygraph)$name)]
E(mygraph)$aa_change_chr <- case_when(
    E(mygraph)$aa_from == E(mygraph)$aa_to ~ "syn",
    E(mygraph)$aa_from != E(mygraph)$aa_to ~ "nonsyn")
saveRDS(mygraph, sprintf("%s/graph01.RDS", out_path))

# D/E landscape analysed in the paper (14,853 genotypes)
mygraph_de <- induced_subgraph(mygraph, intersect(V(mygraph)$name, lib_metadata_de$SV))
dir.create("out_data/03.compare_aa_langscape_de", showWarnings = FALSE, recursive = TRUE)
saveRDS(mygraph_de, "out_data/03.compare_aa_langscape_de/graph_nuc.rds")

import_network_de() %>% V %>% vs_dt -> vs_data_de
import_network_de() %>% E %>% es_dt -> es_data_de
saveRDS(vs_data_de, sprintf("%s/vertices_metadata_de.RDS", out_path))
saveRDS(es_data_de, sprintf("%s/edge_metadata_de.RDS", out_path))

# genetic code table (codon, amino acid)
saveRDS(data.frame(codon = names(GENETIC_CODE), aa = unname(GENETIC_CODE)),
        sprintf("%s/genetic_code.rds", out_path))

cat("genotype graph:", vcount(mygraph), "genotypes,", ecount(mygraph), "edges\n")
cat("D/E landscape: ", vcount(mygraph_de), "genotypes,", ecount(mygraph_de), "edges,",
    length(unique(vs_data_de$aa)), "phenotypes\n")
