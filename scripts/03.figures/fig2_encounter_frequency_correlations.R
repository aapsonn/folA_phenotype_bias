# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. 2 A-F: encounter frequency vs phenotype abundance and fitness on the DHFR (original),
# equal-fitness and equal-abundance landscapes; Spearman tests -> stats/fig2_spearman.txt
# Code from 11.low10_balanced/figure_findability_correlations_6panel.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/fig2_encounter_frequency_correlations.R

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
dir.create("stats", showWarnings = FALSE)

# --- notebook cell 2
df_graphs <- data.frame(
    walk_path = c(
        "walks_nuc_N1e8_from_0.1lowest_balanced_100k.rds",
        "walks_nuc_N1e8_from_0.1lowest_neutral_balanced.rds",
        "walks_mean_any_N1e8_from_0.1lowest_balanced.rds"
    ),
    graph_path = c(
        "graph_nuc.rds",
        "graph_nuc.rds",
        "graph_mean_aa_any.rds"
    ),
    landscape = c("original_nuc", "flat_nuc", "aa_any"),
    landscape_label = c("Original (nuc)", "Flat (nuc neutral)", "Amino acid (aa_any)"),
    stringsAsFactors = FALSE
)

# --- notebook cell 3
parse_annotate_walks <- function(path_walks, path_graph) {
    graph <- readRDS(path_graph)
    vs_data <- graph %>% V %>% vs_dt
    if (is.null(vs_data$aa)) vs_data$aa <- vs_data$name

    rbindlist(list(
        graph %>% E %>% es_dt %>% select(edge, from, to),
        reverse_edges(graph) %>% E %>% es_dt %>% select(edge, from, to)
    )) %>% unique() -> edge_data

    edge_data <- edge_data %>%
        left_join(vs_data %>% select(from = name, aa.from = aa, aa1.from = aa1, aa2.from = aa2, aa3.from = aa3), by = "from") %>%
        left_join(vs_data %>% select(to = name, aa.to = aa, aa1.to = aa1, aa2.to = aa2, aa3.to = aa3), by = "to")

    sim <- readRDS(path_walks)
    sim_len <- sapply(sim, length)
    step_n <- sequence(sim_len)

    data.table(
        edge = unlist(lapply(sim, as_ids)),
        step_n = step_n,
        step_n_rev = rep(sim_len, times = sim_len) - step_n + 1L,
        walkid = rep(seq_along(sim), times = sim_len),
        len = rep(sim_len, times = sim_len)
    ) %>%
        left_join(edge_data, by = "edge")
}

# --- notebook cell 4
lapply(seq_len(nrow(df_graphs)), function(i) {
    parse_annotate_walks(
        file.path(out_path, df_graphs$walk_path[[i]]),
        file.path(graph_path, df_graphs$graph_path[[i]])
    ) %>%
        mutate(
            landscape = df_graphs$landscape[[i]],
            landscape_label = df_graphs$landscape_label[[i]],
            walkid = paste(landscape, walkid, sep = "_")
        )
}) %>% rbindlist(fill = TRUE) -> df_annotate

get_vs_data_de() %>%
    rename(aa.to = aa) %>%
    group_by(aa.to) %>%
    summarise(abundance = n(), fitness = mean(Fitness), .groups = "drop") -> aa_size

data_ep <- df_annotate %>%
    filter(aa.from != aa.to) %>%
    distinct(landscape, landscape_label, walkid, aa.to) %>%   # count each phenotype once per walk
    group_by(landscape, landscape_label, aa.to) %>%
    summarise(E_p = n(), .groups = "drop") %>%
    left_join(aa_size, by = "aa.to") %>%
    mutate(E_p = E_p + 1L)

print(data_ep %>% count(landscape_label))

# --- notebook cell 7
format_p <- function(p) {
    if (p < 0.001) formatC(p, format = "e", digits = 1) else as.character(signif(p, 2))
}

plot_ep_corr <- function(data, landscape_id, xvar, xlab, title = NULL, smooth_method = "lm") {
    d <- data %>% filter(landscape == landscape_id) %>% filter(!is.na(.data[[xvar]]), !is.na(E_p))
    ct <- suppressWarnings(cor.test(d[[xvar]], d$E_p, method = "spearman", exact = FALSE))
    p_label <- if (ct$p.value == 0) "p < 2.2e-16" else sprintf("p = %s", format_p(ct$p.value))
    label <- sprintf("ρ = %.2f\n%s", unname(ct$estimate), p_label)
    label_x <- if (xvar == "abundance") 2 else -Inf
    label_hjust <- if (xvar == "abundance") 0 else -0.05

    p <- ggplot(d, aes(x = .data[[xvar]], y = E_p)) +
        geom_point(alpha = 0.30, shape = 16, size = 0.9, color = "black",
                   position = position_jitter(width = 0.02, height = 0)) +
        geom_smooth(method = smooth_method, se = FALSE, color = "red", linewidth = 0.8) +
        annotate("text", x = label_x, y = Inf, label = label, hjust = label_hjust, vjust = 1.20,
                 color = "blue", size = 4.0, fontface = "bold", lineheight = 0.9) +
        scale_y_log10(labels = scales::label_log()) +
        theme_linedraw2() +
        ylab("Encounter frequency\nlog10(# walks)") +
        xlab(xlab) +
        ggtitle(title) +
        theme(
            legend.position = "none",
            plot.title = element_text(face = "bold", hjust = 0.5, size = 12),
            panel.grid.minor = element_line(linewidth = 0.2),
            panel.grid.major = element_line(linewidth = 0.25)
        )

    if (xvar == "abundance") {
        p <- p + scale_x_log10(breaks = c(3, 10, 30), labels = c("3", "10", "30"))
    }

    p
}

# --- notebook cell 8
p_original_abundance <- plot_ep_corr(data_ep, "original_nuc", "abundance", "Phenotype abundance", "Original DHFR landscape", "lm")
p_flat_abundance     <- plot_ep_corr(data_ep, "flat_nuc",     "abundance", "Phenotype abundance", "Equal-fitness landscape", "lm")
p_aa_abundance       <- plot_ep_corr(data_ep, "aa_any",       "abundance", "Phenotype abundance", "Equal-abundance landscape", "lm")

p_original_fitness <- plot_ep_corr(data_ep, "original_nuc", "fitness", "Fitness", "Original DHFR landscape", "loess")
p_flat_fitness     <- plot_ep_corr(data_ep, "flat_nuc",     "fitness", "Fitness", "Equal-fitness landscape", "loess")
p_aa_fitness       <- plot_ep_corr(data_ep, "aa_any",       "fitness", "Fitness", "Equal-abundance landscape", "loess")

# Spearman tests shown in the panels
sink("stats/fig2_spearman.txt")
for (L in c("original_nuc", "flat_nuc", "aa_any")) for (X in c("abundance", "fitness")) {
    d <- data_ep %>% filter(landscape == L) %>% filter(!is.na(.data[[X]]), !is.na(E_p))
    ct <- suppressWarnings(cor.test(d[[X]], d$E_p, method = "spearman", exact = FALSE))
    cat(sprintf("%-13s E_p vs %-9s  n = %d  rho = %.4f  S = %.0f  p = %.3g\n", L, X, nrow(d), ct$estimate, ct$statistic, ct$p.value))
}
sink()

# --- notebook cell 9
add_panel_margin <- function(p) {
    p + theme(plot.margin = margin(t = 12, r = 18, b = 16, l = 18))
}

# --- notebook cell 10
fig_findability_correlations_6panel <- plot_grid(
    add_panel_margin(p_original_abundance), add_panel_margin(p_original_fitness),
    add_panel_margin(p_flat_abundance),     add_panel_margin(p_flat_fitness),
    add_panel_margin(p_aa_abundance),       add_panel_margin(p_aa_fitness),
    nrow = 3,
    align = "hv"
)
fig(7.2, 9.4)
fig_findability_correlations_6panel

# --- notebook cell 11
library(svglite)
ggsave(file.path(fig_path, "fig2_findability_correlations_6panel.png"),
       fig_findability_correlations_6panel, width = 7.2, height = 9.4, dpi = 300)
ggsave(file.path(fig_path, "fig2_findability_correlations_6panel.pdf"),
       fig_findability_correlations_6panel, width = 7.2, height = 9.4)

ggsave(file.path(fig_path, "fig2_findability_correlations_6panel.svg"),
       fig_findability_correlations_6panel, width = 7.2, height = 9.4)
