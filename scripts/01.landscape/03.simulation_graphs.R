# Author: Andrei Papkou (aapsonn@gmail.com)
# Step 3. Graphs for the adaptive-walk simulations (Kimura fixation probabilities; equal-fitness control).
# Code from 03.compare_aa_langscape_de/02.prepare_adj_matrix.ipynb (cells 1, 4, 5, 8, 9, 10, 11).
# Writes out_data/03.compare_aa_langscape_de/graph_for_simul_*.rds
# Run from the repository root:  Rscript scripts/01.landscape/03.simulation_graphs.R

options(warn = -1)
suppressMessages({
    library(tidyverse)
    library(data.table)
    library(igraph)
})
suppressMessages({
    source("lib/save_read_fast.R")
    source("lib/import_networks.R")
    source("lib/analyse_networks.R")
})
out_path <- "out_data/03.compare_aa_langscape_de"

# (1-math.exp(-2*s))/(1-math.exp(-2*N*s))
kimura.fp = function (s,N){
    (1-exp(-2*s))/(1-exp(-2*N*s)) 
} 

prepare_graph_for_simulation = function(graph,N,keep_peaks = T){

    graph_reversed = reverse_edges(graph)
    graph_combined = graph + graph_reversed

    Fitness_diff_1 = E(graph_combined)$Fitness_diff_1
    Fitness_diff_2 = E(graph_combined)$Fitness_diff_2

    # remove NA values
    Fitness_diff_1[is.na(Fitness_diff_1)] = 0
    Fitness_diff_2[is.na(Fitness_diff_2)] = 0

    # combine fitnesses differences
    E(graph_combined)$Fitness_diff = 
        Fitness_diff_1 - Fitness_diff_2

    E(graph_combined)$kimura_fp = kimura.fp(E(graph_combined)$Fitness_diff,N)

    # remove edges with 0 kimura_fp
    graph_combined = graph_combined - E(graph_combined)[E(graph_combined)$kimura_fp==0]

    # add weights of outgoing edges
    sum_weigts = 
    strength( graph_combined, mode = "out", weights = E(graph_combined)$kimura_fp) %>%
        {data.table(tail = names(.),sum_weigts = .)} 

    # normalize kimura_fp   
    res_norm = data.table(
        tail = tail_of(graph_combined,E(graph_combined)) %>% as_ids,
        kimura_fp  = E(graph_combined)$kimura_fp ) %>%
        left_join(sum_weigts, by= "tail") %>% 
        mutate(fix_prob_norm = kimura_fp/sum_weigts) 
    
    if (!all.equal(
        { tail_of(graph_combined, E(graph_combined)) %>% as_ids },
            res_norm$tail)) {stop("wrong order vertices")}


    E(graph_combined)$fix_prob_norm = res_norm$fix_prob_norm

    # remove outgoing edges from peaks

    if (keep_peaks){
        peaks = graph %>% get_peaks %>% as_ids
        graph_combined = 
            graph_combined - E(graph_combined)[.from(peaks)]
    }

    return(graph_combined)
}

# genotype landscape, N = 1e8 (main simulations)
Gn = readRDS(file = sprintf("%s/graph_nuc.rds", out_path))
saveRDS(prepare_graph_for_simulation (Gn,N=1e8,keep_peaks = T),sprintf("%s/graph_for_simul_nuc_N1e8.rds",out_path))

# equal-abundance landscape, N = 1e8
Gma = readRDS(sprintf("%s/graph_mean_aa_any.rds",out_path))

saveRDS( prepare_graph_for_simulation(Gma,N=1e8,keep_peaks = T), sprintf("%s/graph_for_simul_mean_any_N1e8.rds",out_path))

# genotype landscape, N = 1e3, 1e2, 1e1 (Fig. S8)
Gn = readRDS(file = sprintf("%s/graph_nuc.rds", out_path))
saveRDS(prepare_graph_for_simulation (Gn,N=1e3,keep_peaks = T),sprintf("%s/graph_for_simul_nuc_N1e3.rds",out_path))

saveRDS(prepare_graph_for_simulation (Gn,N=1e2,keep_peaks = T),sprintf("%s/graph_for_simul_nuc_N1e2.rds",out_path))

saveRDS(prepare_graph_for_simulation (Gn,N=1e1,keep_peaks = T),sprintf("%s/graph_for_simul_nuc_N1e1.rds",out_path))
rm(Gn)

# genotype landscape, N = 1e4
Gn = readRDS(file = sprintf("%s/graph_nuc.rds", out_path))
saveRDS(prepare_graph_for_simulation (Gn,N=1e4,keep_peaks = T),sprintf("%s/graph_for_simul_nuc_N1e4.rds",out_path))

# equal-fitness landscape: all steps equally likely
### prepare graph for neutral random walks 

prepare_graph_for_simulation_neutral = function(graph,N){

    graph_reversed = reverse_edges(graph)
    graph_combined = graph + graph_reversed

     # set fitnesses differences equal

    E(graph_combined)$fix_prob_norm = 1

    return(graph_combined)
}

Gn = readRDS(file = sprintf("%s/graph_nuc.rds", out_path))

saveRDS( prepare_graph_for_simulation_neutral(Gn,N=1e8), sprintf("%s/graph_for_simul_nuc_N1e8_neutral.rds",out_path))
