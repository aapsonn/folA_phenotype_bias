# Author: Andrei Papkou (aapsonn@gmail.com)
# Step 1. Genotype landscape and metadata.
# From the DHFR fitness data and the genotype graph of Papkou et al. 2023 (Zenodo 13837982):
#   in_data/fitness_data_wt.csv           fitness of all genotypes (incl. wild type)
#   in_data/graph_largest_component.rds   directed single-nucleotide graph (largest component)
#   in_data/distDF_fitness.rds            fitness of all single-nucleotide genotype pairs
#   in_data/fitness_diff_wald_test_data.RDS  test of the fitness difference of each pair
# Writes out_data/00.make_network/*.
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
    source("lib/save_read_fast.R")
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
# edge p-values: test of the fitness difference of each genotype pair, BH-adjusted over all pairs
# (cells 2-7 of 00.make_network/01.script.ipynb, run on the archive files)

# import fitness data, hamming distance 1
distDF_fitness = readRDS("in_data/distDF_fitness.rds")  %>% 
   filter(hamm.dist==1)

dim(distDF_fitness)
head(distDF_fitness)

# set Fitness >= threshold, remove pairs with Fitness difference = 0
threshold= get_threshold()

distDF_fitness$Fitness_to [distDF_fitness$Fitness_to < threshold] = threshold
distDF_fitness$Fitness_from [distDF_fitness$Fitness_from < threshold] = threshold

distDF_fitness_0 = distDF_fitness %>% 
        mutate(Fitness_diff = Fitness_to - Fitness_from) %>%
        filter(Fitness_diff!=0)

nrow(distDF_fitness)
nrow(distDF_fitness_0)

nrow(distDF_fitness_0)/nrow(distDF_fitness)

## flip pairs so that genotypes with smaller fitness are in the from column

distDF_fitness_0_aligned = 
    distDF_fitness_0 %>% filter(Fitness_diff>0) %>% rbind (.,
        distDF_fitness_0 %>% filter(Fitness_diff<0) %>% 
                        rename (from=to,to=from,
                                Fitness_from=Fitness_to,Fitness_to=Fitness_from) %>% 
                        mutate(Fitness_diff=Fitness_diff*(-1)) %>%
                        select( from,to,hamm.dist,Fitness_to,Fitness_from,Fitness_diff)
                )

nrow(distDF_fitness_0_aligned)

## import p-value data
edge_data = readRDS("in_data/fitness_diff_wald_test_data.RDS")
edge_data = edge_data %>% select(from, to, m_p.value)
head(edge_data)
dim(edge_data)

## flip from and to columns and rbind to original data (needed to merge with fitness data later on)

edge_data = edge_data %>% select(from = to,to = from,m_p.value) %>% rbind(.,edge_data)
dim(edge_data)

edge_data_to_make_graph = distDF_fitness_0_aligned %>% left_join(.,edge_data, by=c("from","to")) 

edge_data_to_make_graph$BH = p.adjust(edge_data_to_make_graph$m_p.value, method = "BH")

dim(distDF_fitness_0_aligned)
dim(edge_data_to_make_graph)
head(edge_data_to_make_graph)
summary(edge_data_to_make_graph$BH)

ed <- as_data_frame(mygraph, what = "edges") %>% select(from, to) %>%
    left_join(edge_data_to_make_graph %>% select(from, to, m_p.value, BH), by = c("from", "to"))
stopifnot(nrow(ed) == ecount(mygraph))
E(mygraph)$m_p.value <- ed$m_p.value
E(mygraph)$BH <- ed$BH

saveRDS(mygraph, sprintf("%s/graph01.RDS", out_path))

# D/E landscape analysed in the paper (14,853 genotypes)
mygraph_de <- induced_subgraph(mygraph, intersect(V(mygraph)$name, lib_metadata_de$SV))
saveRDS(mygraph_de, sprintf("%s/graph_nuc_de.rds", out_path))

import_network_de() %>% V %>% vs_dt -> vs_data_de
import_network_de() %>% E %>% es_dt -> es_data_de
saveRDS(vs_data_de, sprintf("%s/vertices_metadata_de.RDS", out_path))
saveRDS(es_data_de, sprintf("%s/edge_metadata_de.RDS", out_path))

# genotypes and subgraph of each amino acid sequence (phenotype)
vs_data_de %>% pull(aa) %>% unique() -> aa_de
lapply(aa_de, function(AA) {
    vs_data_de %>% filter(aa == AA) %>% pull(name) %>% unique
}) -> aa_sv_list
names(aa_sv_list) <- aa_de
saveRDS(aa_sv_list, sprintf("%s/aa_sv_list_de.rds", out_path))

lapply(aa_de, function(AA) induced_subgraph(mygraph_de, aa_sv_list[[AA]])) -> aa_graph_list
names(aa_graph_list) <- aa_de
saveRDS(aa_graph_list, sprintf("%s/aa_graph_list_de.rds", out_path))

list_subgraphs <- readRDS(sprintf("%s/aa_graph_list_de.rds", out_path))
lapply(list_subgraphs, function(sG) {
    fitness <- V(sG)$Fitness
    data.table(
        aa = first(V(sG)$aa),
        mean.fitness = mean(fitness),
        median.fitness = median(fitness),
        sd.fitness = sd(fitness),
        ecount = ecount(sG),
        vcount = vcount(sG))
}) %>% rbindlist -> subgraph_stats
saveRDS(subgraph_stats, sprintf("%s/subgraph_stats_de.RDS", out_path))

# genetic code table (codon, amino acid)
saveRDS(data.frame(codon = names(GENETIC_CODE), aa = unname(GENETIC_CODE)),
        sprintf("%s/genetic_code.rds", out_path))

cat("genotype graph:", vcount(mygraph), "genotypes,", ecount(mygraph), "edges\n")
cat("D/E landscape: ", vcount(mygraph_de), "genotypes,", ecount(mygraph_de), "edges,",
    length(aa_de), "phenotypes\n")
