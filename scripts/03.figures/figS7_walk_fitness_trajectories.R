# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. S7: fitness along 100 randomly chosen adaptive walks of median length (6 steps).
# Code from 11.low10_balanced/figure_walks_fitness_trajectories.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/figS7_walk_fitness_trajectories.R > stats/figS7_walk_fitness_trajectories.txt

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

# --- notebook cell 1
df_graphs = data.frame(
    walk_path = c("walks_nuc_N1e8_from_0.1lowest_balanced.rds"),
    graph_path = c("graph_nuc.rds"),
    graph = c("nuc_kimura"),
    genotype_string_len = c(9)
)

# --- notebook cell 2
parse_annotate_walks = function(path_walks, path_graph) {
    graph <- readRDS(path_graph)
    vs_data = graph %>% V %>% vs_dt
    if (is.null(vs_data$aa)) vs_data$aa = vs_data$name

    rbind(
        graph %>% E %>% es_dt %>% select(edge, from, to),
        reverse_edges(graph) %>% E %>% es_dt %>% select(edge, from, to)
    ) %>% unique -> edge_data

    edge_data = edge_data %>%
        left_join(., vs_data %>% select(from = name, Fitness_from = Fitness, aa.from = aa), by = "from") %>%
        left_join(., vs_data %>% select(to = name, Fitness_to = Fitness, aa.to = aa), by = "to")

    sim <- readRDS(path_walks)
    sim_len = sapply(sim, length)

    sim2 = data.table(
        edge     = lapply(sim, as_ids) %>% unlist,
        step_n   = sequence(sim_len),
        walkid   = rep(1:length(sim), times = sim_len),
        len      = rep(sim_len, times = sim_len)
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
}) %>% rbindlist(fill = TRUE) -> steps_annotated

# --- notebook cell 4
set.seed(42)
steps_annotated %>%
    filter(len == 6) %>%
    pull(walkid) %>%
    sample(100) -> sample_walkid

# --- notebook cell 5
steps_annotated %>%
    filter(walkid %in% sample_walkid) %>%
    bind_rows(
        steps_annotated %>%
            filter(walkid %in% sample_walkid) %>%
            filter(step_n == len) %>%
            mutate(Fitness_from = Fitness_to) %>%
            mutate(step_n = step_n + 1)
    ) %>%
    ggplot(aes(y = Fitness_from, x = step_n - 1, group = walkid)) +
    geom_line(alpha = 0.8, lwd = 0.1) +
    theme_linedraw2() +
    xlab("Mutational step") +
    ylab("Fitness")

# --- notebook cell 6
ggsave(sprintf("figures/figS7_walks_fitness_trajectories.pdf"), width = 2.8, height = 2.3)
ggsave(sprintf("figures/figS7_walks_fitness_trajectories.png"), width = 2.8, height = 2.3)
