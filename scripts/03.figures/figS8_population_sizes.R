# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. S8: encounter frequency vs abundance for N = 10, 100, 1,000; frequent vs rare fold differences.
# Code from 11.low10_balanced/figure_encounter_freq_vs_abundance_pop_sizes.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/figS8_population_sizes.R > stats/figS8_population_sizes.txt

# --- notebook cell 0
options(warn = -1)
pdf(NULL)  # no Rplots.pdf; figures are written with ggsave

suppressMessages({
    library(Biostrings)
    library(tidyverse)
    library(data.table)
    library(igraph)
    library(svglite)
})

suppressMessages({
    source("lib/save_read_fast.R")
    source("lib/plotting_helpers.R")
    source("lib/import_networks.R")
    source("lib/analyse_networks.R")
})

out_path <- "out_data/11.low10_balanced"
graph_path <- "out_data/03.compare_aa_langscape_de"
my_palette  <- c("#0072B2", "#E69F00", "#009E73")

# --- notebook cell 1
df_graphs = data.frame(
    walk_path = c(
        "walks_nuc_N1e3_from_0.1lowest_balanced_100k.rds",
        "walks_nuc_N1e2_from_0.1lowest_balanced_100k.rds",
        "walks_nuc_N1e1_from_0.1lowest_balanced_100k.rds"
    ),
    graph_path = rep("graph_nuc.rds", 3),
    graph  = c("nuc_1e3", "nuc_1e2", "nuc_1e1"),
    N_exp  = c(3, 2, 1)
)

# --- notebook cell 2
parse_annotate_walks = function(path_walks, path_graph) {
    graph   <- readRDS(path_graph)
    vs_data  <- graph %>% V %>% vs_dt
    if (is.null(vs_data$aa)) vs_data$aa <- vs_data$name

    rbind(
        graph %>% E %>% es_dt %>% select(edge, from, to),
        reverse_edges(graph) %>% E %>% es_dt %>% select(edge, from, to)
    ) %>% unique -> edge_data

    edge_data <- edge_data %>%
        left_join(vs_data %>% select(from = name, aa.from = aa, aa1.from = aa1, aa2.from = aa2, aa3.from = aa3), by = "from") %>%
        left_join(vs_data %>% select(to   = name, aa.to   = aa, aa1.to   = aa1, aa2.to   = aa2, aa3.to   = aa3), by = "to")

    sim     <- readRDS(path_walks)
    sim_len <- sapply(sim, length)

    data.table(
        edge       = lapply(sim, as_ids) %>% unlist,
        step_n_rev = lapply(sim_len, function(S) rev(1:S)) %>% unlist,
        step_n     = lapply(sim_len, function(S) 1:S) %>% unlist,
        walkid     = rep(seq_along(sim), times = sim_len),
        len        = rep(sim_len, times = sim_len)
    ) %>%
        left_join(edge_data, by = "edge")
}

# --- notebook cell 3
lapply(1:nrow(df_graphs), function(S) {
    parse_annotate_walks(
        sprintf("%s/%s", out_path, df_graphs$walk_path[[S]]),
        sprintf("%s/%s", graph_path, df_graphs$graph_path[[S]])
    ) %>%
        mutate(graph  = df_graphs$graph[[S]],
               N_exp  = df_graphs$N_exp[[S]],
               walkid = paste(graph, walkid, sep = "_"))
}) %>% rbindlist(fill = TRUE) -> df_annotate

print(xtabs(~graph, df_annotate))

# --- notebook cell 4
get_vs_data_de() %>%
    rename(aa.to = aa) %>%
    group_by(aa.to) %>%
    summarise(abundance = n(), fitness = mean(Fitness)) %>%
    mutate(size_cut = cut(abundance, breaks = c(1, 7, 31, 72))) -> aa_size

# --- notebook cell 5
# all (graph x aa.to) combinations so unvisited phenotypes get n=0
get_vs_data_de() %>% select(aa.to = aa) %>% unique %>%
    cross_join(data.frame(graph = unique(df_annotate$graph),
                          N_exp = df_graphs$N_exp[match(unique(df_annotate$graph), df_graphs$graph)])) -> aa_graph_data

df_annotate %>%
    filter(aa.from != aa.to) %>%
    distinct(graph, N_exp, walkid, aa.to) %>%   # count each phenotype once per walk
    group_by(graph, N_exp, aa.to) %>%
    summarise(n = n(), .groups = "drop") %>%
    full_join(aa_graph_data, by = c("graph", "N_exp", "aa.to")) %>%
    replace_na(list(n = 0)) %>%
    group_by(graph) %>%
    mutate(n_norm = (n + 1) / sum(n + 1)) %>%
    left_join(aa_size, by = "aa.to") -> data_encounter_freq

data_encounter_freq <- data_encounter_freq %>%
    mutate(N_exp = factor(N_exp, levels = c(8, 4, 3, 2, 1)))

# --- notebook cell 6
# Fold difference in E_p between frequent (>=32 genotypes) and rare (<8 genotypes) phenotypes,
# per population size: Wilcoxon rank-sum test on log10(E_p + 1); fold = 10^(location shift), CI likewise.
data_encounter_freq %>%
    filter(graph %in% c("nuc_1e1", "nuc_1e2", "nuc_1e3")) %>%
    group_by(graph) %>%
    group_modify(function(d, key) {
        freq <- log10(d$n[d$size_cut == "(31,72]"] + 1)
        rare <- log10(d$n[d$size_cut == "(1,7]"] + 1)
        w <- wilcox.test(freq, rare, exact = FALSE, conf.int = TRUE)
        tibble(n_frequent = length(freq), n_rare = length(rare),
               W = unname(w$statistic), p = w$p.value,
               fold = 10^unname(w$estimate),
               fold_ci_low = 10^w$conf.int[1], fold_ci_high = 10^w$conf.int[2])
    }) %>%
    ungroup() %>%
    mutate(across(c(fold, fold_ci_low, fold_ci_high), ~ round(.x, 2))) -> fold_differences

print(fold_differences, width = Inf)

# --- notebook cell 9

format_p <- function(p) {
    if (p == 0) "< 2.2e-16" else if (p < 0.001) formatC(p, format = "e", digits = 1) else as.character(signif(p, 2))
}

data_plot <- data_encounter_freq %>%
    filter(graph %in% c("nuc_1e1", "nuc_1e2", "nuc_1e3")) %>%
    mutate(N_exp = factor(as.character(N_exp), levels = c("1", "2", "3")))

data_cor <- data_plot %>%
    group_by(N_exp) %>%
    summarise(
        cor_test = list(suppressWarnings(cor.test(abundance, n, method = "spearman", exact = FALSE))),
        .groups = "drop"
    ) %>%
    mutate(
        rho = map_dbl(cor_test, ~ unname(.x$estimate)),
        p_value = map_dbl(cor_test, "p.value"),
        p_label = if_else(p_value == 0, "p < 2.2e-16", sprintf("p = %s", map_chr(p_value, format_p))),
        label = sprintf("\u03c1 = %.2f\n%s", rho, p_label)
    )

data_plot %>%
    ggplot(aes(x = abundance, y = n)) +
    geom_point( alpha = 0.5, shape = 16, size = 1) +
    scale_y_log10(labels = scales::label_log()) +
    scale_x_log10() +
    geom_smooth(method = "lm", se = FALSE, color = "red", linewidth = 0.7) +
    geom_text(
        data = data_cor,
        aes(x = 2, y = Inf, label = label),
        inherit.aes = FALSE,
        hjust = 0, vjust = 1.20,
        color = "blue", size = 3.0, fontface = "bold", lineheight = 0.9
    ) +
    # scale_color_manual(values = my_palette) +
    facet_wrap(~N_exp, nrow = 1, labeller = as_labeller(c("1" = "N=10", "2" = "N=100", "3" = "N=1000"))) +
    theme_linedraw2() +
    ylab("Encounter frequency, log10") +
    xlab("Phenotype abundance (# synonymous genotypes)") +
    theme(legend.position = "none")

print(data_cor %>% select(N_exp, rho, p_value))

# --- notebook cell 10
ggsave(sprintf("figures/figS8_encounter_freq_vs_abundance_pop_sizes.pdf"), width = 6, height = 2.2, device = cairo_pdf)
ggsave(sprintf("figures/figS8_encounter_freq_vs_abundance_pop_sizes.png"), width = 6, height = 2.2, dpi = 300)
ggsave(sprintf("figures/figS8_encounter_freq_vs_abundance_pop_sizes.svg"), width = 6, height = 2.2, device = svglite::svglite)
