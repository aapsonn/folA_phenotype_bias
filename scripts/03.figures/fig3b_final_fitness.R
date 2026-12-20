# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. 3B: fitness at the end of adaptive walks, DHFR vs equal-abundance landscape.
# Code from 11.low10_balanced/figure_cumulative_final_fitness_nuc_vs_aa_any.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/fig3b_final_fitness.R > stats/fig3b_final_fitness.txt

# --- notebook cell 0
options(warn = -1)
pdf(NULL)  # no Rplots.pdf; figures are written with ggsave

suppressMessages({
    library(tidyverse)
    library(data.table)
    library(igraph)
})

suppressMessages({
    source("lib/plotting_helpers.R")
})

out_path <- "out_data/11.low10_balanced"
graph_path <- "out_data/03.compare_aa_langscape_de"
plot_cols <- c("Original DHFR landscape" = "black", "Equal-abundance landscape" = "red")

# --- notebook cell 1
df_graphs <- data.frame(
    walk_path = c(
        "walks_nuc_N1e8_from_0.1lowest_balanced_100k.rds",
        "walks_mean_any_N1e8_from_0.1lowest_balanced.rds"
    ),
    graph_path = c(
        "graph_nuc.rds",
        "graph_mean_aa_any.rds"
    ),
    graph = c("nuc", "aa_any"),
    graph_label = c("Original DHFR landscape", "Equal-abundance landscape")
)

df_graphs

# --- notebook cell 2
parse_final_step_fitness <- function(path_walks, path_graph, graph_name, graph_label) {
    graph <- readRDS(path_graph)

    edge_data <- as_data_frame(graph, what = "edges") %>%
        select(from, to) %>%
        mutate(edge = paste(from, to, sep = "|")) %>%
        bind_rows(
            as_data_frame(graph, what = "edges") %>%
                select(from = to, to = from) %>%
                mutate(edge = paste(from, to, sep = "|"))
        ) %>%
        distinct(edge, .keep_all = TRUE)

    vertex_data <- as_data_frame(graph, what = "vertices") %>%
        rownames_to_column("vertex") %>%
        mutate(
            aa.to = if ("aa" %in% names(.)) aa else name,
            final_fitness = Fitness
        ) %>%
        select(to = name, aa.to, final_fitness)

    sim <- readRDS(path_walks)
    sim_len <- sapply(sim, length)

    data.table(
        edge = unlist(lapply(sim, as_ids)),
        step_n = sequence(sim_len),
        walkid = rep(seq_along(sim), times = sim_len),
        len = rep(sim_len, times = sim_len)
    ) %>%
        filter(step_n == len) %>%
        left_join(edge_data, by = "edge") %>%
        left_join(vertex_data, by = "to") %>%
        mutate(graph = graph_name, graph_label = graph_label) %>%
        select(graph, graph_label, walkid, aa.to, final_fitness)
}

# --- notebook cell 3
lapply(seq_len(nrow(df_graphs)), function(i) {
    parse_final_step_fitness(
        path_walks = sprintf("%s/%s", out_path, df_graphs$walk_path[[i]]),
        path_graph = sprintf("%s/%s", graph_path, df_graphs$graph_path[[i]]),
        graph_name = df_graphs$graph[[i]],
        graph_label = df_graphs$graph_label[[i]]
    )
}) %>%
    rbindlist(fill = TRUE) %>%
    filter(!is.na(final_fitness)) -> data_final_fitness

data_final_fitness %>%
    group_by(graph_label) %>%
    summarise(
        total_walks = n(),
        mean_final_fitness = mean(final_fitness),
        median_final_fitness = median(final_fitness),
        .groups = "drop"
    )

# --- notebook cell 4

p <- data_final_fitness %>%
    ggplot(aes(x = final_fitness, color = graph_label)) +
    stat_ecdf(geom = "step", linewidth = 0.75) +
    scale_color_manual(values = plot_cols) +
    scale_y_continuous(labels = scales::label_percent(accuracy = 1), limits = c(0, 1)) +
    theme_linedraw2() +
    labs(
        x = "Fitness at the end of walk",
        y = "Cumulative density",
        color = NULL
    ) +
    theme(legend.position = "top", legend.direction = "vertical")

p

# --- notebook cell 5
endpoint_fitness_counts <- data_final_fitness %>%
    count(graph_label, aa.to, final_fitness, name = "walks") %>%
    group_by(graph_label) %>%
    arrange(final_fitness, .by_group = TRUE) %>%
    mutate(
        fraction = walks / sum(walks),
        cumulative_fraction = cumsum(fraction)
    ) %>%
    ungroup()

endpoint_fitness_counts %>%
    filter(graph_label == "Equal-abundance landscape")

# --- notebook cell 6
endpoint_fitness_summary <- data_final_fitness %>%
    group_by(graph_label) %>%
    summarise(
        n_walks = n(),
        n_final_phenotypes = n_distinct(aa.to),
        n_final_fitness_values = n_distinct(final_fitness),
        mean_final_fitness = mean(final_fitness),
        sd_final_fitness = sd(final_fitness),
        median_final_fitness = median(final_fitness),
        .groups = "drop"
    )

endpoint_fitness_summary

wilcox.test(
    final_fitness ~ graph_label,
    data = data_final_fitness,
    conf.int = TRUE
)

# --- notebook cell 7
ggsave(sprintf("figures/fig3b_cumulative_final_fitness_nuc_vs_aa_any.pdf"), p, width = 2.8, height = 2.6)
ggsave(sprintf("figures/fig3b_cumulative_final_fitness_nuc_vs_aa_any.png"), p, width = 2.8, height = 2.6, dpi = 300)
