# Author: Andrei Papkou (aapsonn@gmail.com)
# Statistics in the text: encounter frequency vs abundance / fitness (DHFR and equal-fitness landscape), frequent vs rare phenotypes (Wilcoxon), 20 most encountered phenotypes on the equal-fitness landscape.
# Code from 11.low10_balanced/figure_phenotype_findability_selection_vs_neutral.ipynb.
# Run from the repository root:  Rscript scripts/04.statistics/encounter_frequency_selection_vs_equal_fitness.R > stats/encounter_frequency_selection_vs_equal_fitness.txt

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
        "walks_nuc_N1e8_from_0.1lowest_balanced_100k.rds",
        "walks_nuc_N1e8_from_0.1lowest_neutral_balanced.rds"
    ),
    graph_path = c(
        "graph_nuc.rds",
        "graph_nuc.rds"
    ),
    graph = c("nuc_kimura", "nuc_neutral"),
    genotype_string_len = c(9, 9)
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
data_encounter_freq = df_annotate %>%
    filter(graph %in% c("nuc_kimura")) %>%
    filter(aa.from != aa.to) %>%
    distinct(graph, walkid, aa.to) %>%   # count each phenotype once per walk
    group_by(graph, aa.to) %>%
    summarise(n = n()) %>%
    left_join(., aa_size)

# --- notebook cell 9
data_encounter_freq_neut = df_annotate %>%
    filter(graph %in% c("nuc_neutral")) %>%
    filter(aa.from != aa.to) %>%
    distinct(graph, walkid, aa.to) %>%   # count each phenotype once per walk
    group_by(graph, aa.to) %>%
    summarise(n = n()) %>%
    left_join(., aa_size)

# --- notebook cell 16
print(dim(data_encounter_freq))
data_encounter_freq  %>% 
ungroup() %>% 
select(abundance, n)  %>% 
mutate (n= log10(n)) %>% 
{cor.test(.$abundance, .$n, method = "spearman")}  %>% 
{
print("Correlation phenotype abundance vs. encounter frequency" );
print(.);
print(.$p.value)}

# --- notebook cell 18
print(dim(data_encounter_freq))
data_encounter_freq  %>% 
ungroup() %>% 
mutate (n= log10(n)) %>% 
{
cor.test(.$fitness, .$n, method = "spearman")}  %>% 
{
print("Correlation fitness vs. encounter frequency" );
print(.);
print(.$p.value)}

# --- notebook cell 19
print(dim(data_encounter_freq_neut))
data_encounter_freq_neut  %>% 
ungroup() %>% 
select(abundance, n)  %>% 
mutate (n= log10(n)) %>% 
{cor.test(.$abundance, .$n, method = "spearman")}  %>% 
{
print("No selection: Correlation phenotype abundance vs. encounter frequency" );
print(.);
print(.$p.value)}

# --- notebook cell 20
# Wilcoxon test: rare vs frequent phenotypes — selection
rare_sel  <- data_encounter_freq %>% filter(size_cut == '(1,7]')   %>% pull(n)
freq_sel  <- data_encounter_freq %>% filter(size_cut == '(31,72]') %>% pull(n)

test_sel <- wilcox.test(
    x = log10(freq_sel),
    y = log10(rare_sel),
    exact    = FALSE,
    conf.int = TRUE
)

print("Selection — Wilcoxon test: frequent vs rare phenotype encounter frequency")
print(test_sel)
cat(sprintf("W = %.0f, p = %.3e, location shift estimate = %.3f (95%% CI: %.3f – %.3f)\n",
    test_sel$statistic, test_sel$p.value,
    test_sel$estimate, test_sel$conf.int[1], test_sel$conf.int[2]))

cat(sprintf("fold difference frequent vs rare = %.2f (95%% CI: %.2f - %.2f)\n", 10^test_sel$estimate, 10^test_sel$conf.int[1], 10^test_sel$conf.int[2]))

# --- notebook cell 22
# Wilcoxon test: rare vs frequent phenotypes — neutral
rare_neut <- data_encounter_freq_neut %>% filter(size_cut == '(1,7]')   %>% pull(n)
freq_neut <- data_encounter_freq_neut %>% filter(size_cut == '(31,72]') %>% pull(n)

test_neut <- wilcox.test(
    x = log10(freq_neut),
    y = log10(rare_neut),
    exact    = FALSE,
    conf.int = TRUE
)

print("Neutral — Wilcoxon test: frequent vs rare phenotype encounter frequency")
print(test_neut)
cat(sprintf("W = %.0f, p = %.3e, location shift estimate = %.3f (95%% CI: %.3f – %.3f)\n",
    test_neut$statistic, test_neut$p.value,
    test_neut$estimate, test_neut$conf.int[1], test_neut$conf.int[2]))

cat(sprintf("fold difference frequent vs rare = %.2f (95%% CI: %.2f - %.2f)\n", 10^test_neut$estimate, 10^test_neut$conf.int[1], 10^test_neut$conf.int[2]))

# --- notebook cell 23
print(data_encounter_freq_neut  %>% arrange(-n) %>% head(20))
