# Author: Andrei Papkou (aapsonn@gmail.com)
# Step 4. Start genotypes of the adaptive walks: the 40 lowest-fitness phenotypes with D and the
# 40 with E at position 27 (80 phenotypes), and all genotypes encoding them.
# Code from 11.low10_balanced/01.define_start_genotypes.ipynb.
# Writes out_data/11.low10_balanced/start_aa_0.1lowest_balanced.rds, start_nuc_0.1lowest_balanced.rds
# Run from the repository root:  Rscript scripts/02.adaptive_walks/01.define_start_genotypes.R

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
out_path <- "out_data/11.low10_balanced"
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)

aa_graph <- readRDS("out_data/03.compare_aa_langscape_de/graph_mean_aa.rds")

vs <- aa_graph %>% V %>% vs_dt

start_D <- vs %>%
    filter(aa2 == "D") %>%
    arrange(Fitness) %>%
    head(40) %>%
    pull(name)

start_E <- vs %>%
    filter(aa2 == "E") %>%
    arrange(Fitness) %>%
    head(40) %>%
    pull(name)

start_aa_0.1lowest <- c(start_D, start_E)

cat("D starts:", length(start_D), "\n")
cat("E starts:", length(start_E), "\n")
cat("Total aa starts:", length(start_aa_0.1lowest), "\n")

saveRDS(start_aa_0.1lowest, file = sprintf("%s/start_aa_0.1lowest_balanced.rds", out_path))

import_network_de() %>% V %>% vs_dt %>%
    filter(aa %in% start_aa_0.1lowest) %>%
    pull(name) -> start_nuc_0.1lowest

cat("Total nuc starts:", length(start_nuc_0.1lowest), "\n")

saveRDS(start_nuc_0.1lowest, sprintf("%s/start_nuc_0.1lowest_balanced.rds", out_path))

# check: second amino acid
start_aa_0.1lowest %>%
    {data.frame(aa = .)} %>%
    mutate(aa2 = substr(aa, 2, 2)) %>%
    count(aa2) %>% print
