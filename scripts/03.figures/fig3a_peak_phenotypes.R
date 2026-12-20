# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. 3A: adaptive walks ending at each peak phenotype; frequent vs rare peak phenotypes (Wilcoxon).
# Code from 11.low10_balanced/figure_phenotype_findability_peaks_nuc.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/fig3a_peak_phenotypes.R > stats/fig3a_peak_phenotypes.txt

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
    walk_path = c(
        "walks_nuc_N1e8_from_0.1lowest_balanced_100k.rds"
    ),
    graph_path = c(
        "graph_nuc.rds"
    ),
    graph = c("nuc_kimura"),
    genotype_string_len = c(9)
)

# --- notebook cell 2
parse_annotate_walks = function(path_walks, path_graph) {
    graph <- readRDS(path_graph)
    vs_data = graph %>% V %>% vs_dt
    if (is.null(vs_data$aa)) vs_data$aa = vs_data$name

    rbindlist(list(
        graph %>% E %>% es_dt %>% select(edge, from, to),
        reverse_edges(graph) %>% E %>% es_dt %>% select(edge, from, to)
    )) %>% unique -> edge_data

    edge_data = edge_data %>%
        left_join(., vs_data %>% select(from = name, aa.from = aa, aa1.from = aa1, aa2.from = aa2, aa3.from = aa3), by = "from") %>%
        left_join(., vs_data %>% select(to = name, aa.to = aa, aa1.to = aa1, aa2.to = aa2, aa3.to = aa3), by = "to")

    sim <- readRDS(path_walks)
    sim_len = sapply(sim, length)

    step_n = sequence(sim_len)
    sim2 = data.table(
        edge     = unlist(lapply(sim, as_ids)),
        step_n   = step_n,
        step_n_rev = rep(sim_len, times = sim_len) - step_n + 1L,
        walkid   = rep(1:length(sim), times = sim_len),
        len      = rep(sim_len, times = sim_len)
    )

    sim2 %>% left_join(., edge_data, by = "edge")
}

# --- notebook cell 3
out_path <- "out_data/11.low10_balanced"
graph_path <- "out_data/03.compare_aa_langscape_de"

lapply(1:nrow(df_graphs), function(S) {
    path_walks = sprintf("%s/%s", out_path, df_graphs$walk_path[[S]])
    path_graph = sprintf("%s/%s", graph_path, df_graphs$graph_path[[S]])
    parse_annotate_walks(path_walks, path_graph) %>%
        mutate(graph = df_graphs$graph[[S]]) %>%
        mutate(walkid = paste(graph, walkid, sep = "_"))
}) %>% rbindlist(fill = TRUE) -> df_annotate

# --- notebook cell 4
get_vs_data_de() %>% rename(aa.to = aa) %>% group_by(aa.to) %>%
    summarise(n = n(), fitness = mean(Fitness)) %>%
    mutate(size_cut = cut(n, breaks = c(1, 7, 31, 72))) %>%
    select(aa.to, abundance = n, fitness, size_cut) -> aa_size

# --- notebook cell 5
df_annotate %>%
    filter(step_n == len) %>%
    group_by(graph, aa.to) %>%
    summarise(n = n()) %>%
    reshape2::dcast(aa.to ~ graph, value.var = "n", fill = 0) %>%
    filter(nuc_kimura > 0) %>%
    left_join(aa_size, by = "aa.to") -> peaks_findability

# --- notebook cell 6
fig(7, 2.3)
peaks_findability %>%
    ggplot(aes(x = reorder(aa.to, nuc_kimura), y = nuc_kimura, fill = size_cut)) +
    geom_col() +
    scale_fill_manual(values = my_palette, name = "Peak phenotype\nabundance") +
    theme_linedraw2() +
    theme(axis.text.x = element_text(vjust = 0.5, angle = 90)) +
    annotate(geom = "text", label = "*", x = "KEM", y = 2000, col = "red", size = 10) +
    xlab("Peak phenotype") +
    ylab("# walks\nper peak phenotype")

# --- notebook cell 7
ggsave(sprintf("figures/fig3a_phenotype_findability_peaks_nuc.pdf"), width = 7, height = 2.3)
ggsave(sprintf("figures/fig3a_phenotype_findability_peaks_nuc.png"), width = 7, height = 2.3)

# --- notebook cell 9
wilcox.test(
    peaks_findability %>% filter(size_cut == "(31,72]") %>% pull(nuc_kimura) %>% log10,
    peaks_findability %>% filter(size_cut == "(1,7]")   %>% pull(nuc_kimura) %>% log10,
    conf.int = TRUE
) -> test_peaks
test_peaks
cat(sprintf("fold difference = %.2f [95%% CI: %.2f – %.2f]\n",
    10^test_peaks$estimate, 10^test_peaks$conf.int[1], 10^test_peaks$conf.int[2]))

# --- notebook cell 11
print(peaks_findability  %>%  arrange(-nuc_kimura))

# --- notebook cell 12
print(peaks_findability  %>%  arrange(-fitness))
