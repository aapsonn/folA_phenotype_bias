# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. 5B: proportion of nonsynonymous mutations leading to rare / intermediate / frequent phenotypes per step.
# Code from 11.low10_balanced/figure_proportion_mutations_by_phenotype.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/fig5b_mutations_by_phenotype_class.R > stats/fig5b_mutations_by_phenotype_class.txt

# --- notebook cell 0
options(warn = -1)
pdf(NULL)  # no Rplots.pdf; figures are written with ggsave

suppressMessages({
    library(Biostrings)
    library(tidyverse)
    library(data.table)
    library(igraph)
})

suppressMessages({
    source("lib/save_read_fast.R")
    source("lib/plotting_helpers.R")
    source("lib/import_networks.R")
    source("lib/analyse_networks.R")
})

out_path <- "out_data/11.low10_balanced"
graph_path <- "out_data/03.compare_aa_langscape_de"
my_palette = c("#0072B2", "#E69F00", "#009E73")

# --- notebook cell 1
df_graphs = data.frame(
    walk_path = c("walks_nuc_N1e8_from_0.1lowest_balanced_100k.rds"),
    graph_path = c("graph_nuc.rds"),
    graph = c("nuc"),
    genotype_string_len = c(9)
)

# --- notebook cell 2
# keeps all edge attributes (including aa_change_chr) from the graph
parse_annotate_walks = function(path_walks, path_graph) {
    graph <- readRDS(path_graph)
    vs_data = graph %>% V %>% vs_dt
    if (is.null(vs_data$aa)) vs_data$aa = vs_data$name

    graph %>% E %>% es_dt -> edge_data

    edge_data = edge_data %>%
        left_join(., vs_data %>% select(from = name, aa.from = aa, aa1.from = aa1, aa2.from = aa2, aa3.from = aa3), by = "from") %>%
        left_join(., vs_data %>% select(to = name, aa.to = aa, aa1.to = aa1, aa2.to = aa2, aa3.to = aa3), by = "to")

    sim <- readRDS(path_walks)
    sim_len = sapply(sim, length)

    sim2 = data.table(
        edge       = lapply(sim, as_ids) %>% unlist,
        step_n_rev = lapply(sim_len, function(S) rev(1:S)) %>% unlist,
        step_n     = sequence(sim_len),
        walkid     = rep(1:length(sim), times = sim_len),
        len        = rep(sim_len, times = sim_len)
    )

    sim2 %>% left_join(., edge_data, by = "edge")
}

# --- notebook cell 3
lapply(1:nrow(df_graphs), function(S) {
    path_walks = sprintf("%s/%s", out_path, df_graphs$walk_path[[S]])
    path_graph = sprintf("%s/%s", graph_path, df_graphs$graph_path[[S]])
    parse_annotate_walks(path_walks, path_graph) %>%
        mutate(graph = df_graphs$graph[[S]]) %>%
        mutate(walkid = paste(graph, walkid, sep = "_"))
}) %>% rbindlist(fill = TRUE) -> df_annotate

# --- notebook cell 4
get_vs_data_de() %>% group_by(aa) %>%
    summarise(size = n()) %>%
    rename(aa.to = aa) %>%
    mutate(size_cut = cut(size, breaks = c(1, 7, 31, 72))) -> aa_size

# --- notebook cell 5
df_annotate %>% filter(graph == "nuc") %>%
    left_join(aa_size) %>%
    filter(len < 11 & len > 1) %>%
    filter(aa_change_chr == "nonsyn") %>%
    group_by(step_n, len, size_cut) %>%
    summarise(n = n()) %>%
    group_by(step_n, len) %>%
    mutate(freq = n / sum(n)) %>%
    ggplot(aes(y = freq, x = step_n, group = paste(len, size_cut), color = size_cut)) +
    geom_line(alpha = 0.8) +
    geom_point(shape = 16, size = 1) +
    scale_color_manual(values = my_palette, name = "Mutation leading\nto phenotype") +
    scale_x_continuous(breaks = c(2, 4, 6, 8, 10)) +
    xlab("Mutational step") +
    ylab("Proportion of mutations") +
    theme_linedraw2()

# --- notebook cell 6
ggsave(sprintf("figures/fig5b_proportion_mutations_by_phenotype.pdf"), width = 3.5, height = 2.1)
ggsave(sprintf("figures/fig5b_proportion_mutations_by_phenotype.png"), width = 3.5, height = 2.1)
