# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. S4: encounter frequency, abundance and fitness of the most abundant, highest-fitness and most encountered phenotypes.
# Code from 11.low10_balanced/figure_top_phenotype_groups_ep_abundance_fitness.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/figS4_top_phenotype_groups.R > stats/figS4_top_phenotype_groups.txt

# --- notebook cell 1
options(warn = -1)
pdf(NULL)  # no Rplots.pdf; figures are written with ggsave

suppressMessages({
    library(Biostrings)
    library(tidyverse)
    library(data.table)
    library(igraph)
    library(cowplot)
})

suppressMessages({
    source("lib/save_read_fast.R")
    source("lib/plotting_helpers.R")
    source("lib/import_networks.R")
    source("lib/analyse_networks.R")
})

out_path <- "out_data/11.low10_balanced"
graph_path <- "out_data/03.compare_aa_langscape_de"
fig_path <- "figures"

# --- notebook cell 2
parse_annotate_walks <- function(path_walks, path_graph) {
    graph <- readRDS(path_graph)
    vs_data <- graph %>% V %>% vs_dt
    if (is.null(vs_data$aa)) vs_data$aa <- vs_data$name

    rbindlist(list(
        graph %>% E %>% es_dt %>% select(edge, from, to),
        reverse_edges(graph) %>% E %>% es_dt %>% select(edge, from, to)
    )) %>% unique() -> edge_data

    edge_data <- edge_data %>%
        left_join(vs_data %>% select(from = name, aa.from = aa), by = "from") %>%
        left_join(vs_data %>% select(to = name, aa.to = aa), by = "to")

    sim <- readRDS(path_walks)
    sim_len <- sapply(sim, length)
    step_n <- sequence(sim_len)

    data.table(
        edge = unlist(lapply(sim, as_ids)),
        step_n = step_n,
        walkid = rep(seq_along(sim), times = sim_len),
        len = rep(sim_len, times = sim_len)
    ) %>%
        left_join(edge_data, by = "edge")
}

df_annotate <- parse_annotate_walks(
    file.path(out_path, "walks_nuc_N1e8_from_0.1lowest_balanced_100k.rds"),
    file.path(graph_path, "graph_nuc.rds")
)

get_vs_data_de() %>%
    rename(aa = aa) %>%
    group_by(aa) %>%
    summarise(abundance = n(), fitness = mean(Fitness), .groups = "drop") -> aa_size

data_ep <- df_annotate %>%
    filter(aa.from != aa.to) %>%
    distinct(walkid, aa.to) %>%   # count each phenotype once per walk
    group_by(aa = aa.to) %>%
    summarise(E_p = n(), .groups = "drop") %>%
    left_join(aa_size, by = "aa") %>%
    mutate(E_p = E_p + 1L)

data_ep %>% summarise(phenotypes = n(), max_abundance = max(abundance), max_E_p = max(E_p), max_fitness = max(fitness))

# --- notebook cell 3
group_levels <- c(
    "Most abundant",
    "20 highest-fitness",
    "20 most frequently encountered"
)

top_abundant <- data_ep %>%
    filter(abundance == max(abundance, na.rm = TRUE)) %>%
    mutate(group = "Most abundant")

# --- notebook cell 4

top_fitness <- data_ep %>%
    slice_max(order_by = fitness, n = 20, with_ties = FALSE) %>%
    mutate(group = "20 highest-fitness")

# --- notebook cell 5

top_ep <- data_ep %>%
    slice_max(order_by = E_p, n = 20, with_ties = FALSE) %>%
    mutate(group = "20 most frequently encountered")

selected_phenotypes <- bind_rows(top_abundant, top_fitness, top_ep) %>%
    mutate(group = factor(group, levels = group_levels)) %>%
    arrange(group, desc(E_p), aa) %>%
    group_by(group) %>%
    mutate(group_rank = row_number()) %>%
    ungroup() %>%
    mutate(x_id = paste(group, group_rank, aa, sep = "__"))

x_levels <- selected_phenotypes$x_id
x_labels <- setNames(selected_phenotypes$aa, selected_phenotypes$x_id)

group_bounds <- selected_phenotypes %>%
    count(group, name = "n") %>%
    mutate(end = cumsum(n), start = end - n + 1, mid = (start + end) / 2)

group_separators <- group_bounds$end[-nrow(group_bounds)] + 0.5

print(selected_phenotypes %>% count(group))
print(selected_phenotypes %>% select(group, aa, E_p, abundance, fitness), n = Inf)

# --- notebook cell 6
plot_data <- selected_phenotypes %>%
    select(group, aa, x_id, E_p, abundance, fitness) %>%
    pivot_longer(
        cols = c(E_p, abundance, fitness),
        names_to = "metric",
        values_to = "value"
    ) %>%
    mutate(
        x_id = factor(x_id, levels = x_levels),
        metric = factor(
            metric,
            levels = c("E_p", "abundance", "fitness"),
            labels = c("Encounter\nfrequency\n(log₁₀)", "Phenotype\nabundance\n(log₂)", "Mean fitness")
        ),
        value_plot = case_when(
            metric == "Encounter\nfrequency\n(log₁₀)" ~ log10(value),
            metric == "Phenotype\nabundance\n(log₂)" ~ log2(value),
            TRUE ~ value
        )
    )

group_label_data <- group_bounds %>%
    mutate(x_id = factor(x_levels[round(mid)], levels = x_levels))

# --- notebook cell 7
p_group_header <- ggplot(group_label_data, aes(x = x_id, y = 1, label = group)) +
    geom_text(fontface = "plain", size = 15 / .pt) +
    geom_vline(xintercept = group_separators, linetype = "dashed", linewidth = 0.35, color = "grey50") +
    scale_x_discrete(drop = FALSE) +
    coord_cartesian(ylim = c(0.7, 1.3), clip = "off") +
    theme_void() +
    theme(
        plot.background = element_rect(fill = "white", color = NA),
        panel.background = element_rect(fill = "white", color = NA),
        plot.margin = margin(t = 2, r = 10, b = 0, l = 10)
    )

p_top_phenotype_groups_body <- ggplot(plot_data, aes(x = x_id, y = value_plot)) +
    # geom_col(width = 0.78, fill = "grey35") +
    geom_point(size= 3, fill = "grey35") +
    # geom_linerange(aes(ymin = 0, ymax=value))+
    geom_vline(xintercept = group_separators, linetype = "dashed", linewidth = 0.35, color = "grey50") +
    facet_grid(metric ~ ., scales = "free_y", switch = "y") +
    scale_x_discrete(labels = x_labels) +
    labs(x = NULL, y = NULL) +
    theme_bw() +
    theme(
        legend.position = "none",
        axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 8),
        axis.text.y = element_text(size = 12),
        strip.placement = "outside",
        strip.background = element_blank(),
        strip.text.y.left = element_text(angle = 90, face = "plain", size = 15, margin = margin(r = 8, l = 8)),
        panel.grid.major.x = element_blank(),
        panel.grid.minor = element_blank(),
        panel.spacing.y = unit(0.55, "lines"),
        plot.margin = margin(t = 0, r = 10, b = 8, l = 30)
    )

p_top_phenotype_groups <- plot_grid(
    p_group_header,
    p_top_phenotype_groups_body,
    ncol = 1,
    align = "v",
    axis = "lr",
    rel_heights = c(0.08, 1)
)

fig(11, 6.4)
p_top_phenotype_groups

# --- notebook cell 8
ggsave(file.path(fig_path, "figS4_top_phenotype_groups_ep_abundance_fitness.png"),
       p_top_phenotype_groups, width = 11, height = 6.4, dpi = 300)
ggsave(file.path(fig_path, "figS4_top_phenotype_groups_ep_abundance_fitness.pdf"),
       p_top_phenotype_groups, width = 11, height = 6.4)
