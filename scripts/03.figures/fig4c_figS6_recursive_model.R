# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. 4C (recursive model vs adaptive walks) and Fig. S6 (incoming single-step paths vs abundance).
# Code from 11.low10_balanced/figure_phenotype_findability_recursive_nuc.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/fig4c_figS6_recursive_model.R > stats/fig4c_figS6_recursive_model.txt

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
break_cycles = function(graph) {
    if (is.null(E(graph)$fix_prob_norm)) stop("require attribute fix_prob_norm")
    feedback_arc_set(graph, weights = E(graph)$fix_prob_norm) -> edges_to_remove
    graph - edges_to_remove
}

get_empirical_start_probs = function(path_walks, graph) {
    walks   = readRDS(path_walks)
    edge_df = E(graph) %>% es_dt %>% select(edge, from)

    start_edges = lapply(walks, function(w) {
        ids = as_ids(w)
        if (length(ids) == 0) return(NA_character_)
        ids[1]
    }) %>% unlist()

    tibble(edge = start_edges) %>%
        filter(!is.na(edge)) %>%
        left_join(edge_df, by = "edge") %>%
        count(from, name = "n") %>%
        mutate(start_prob = n / sum(n)) %>%
        rename(v = from)
}

compute_expected_visits_from_probs = function(graph, start_prob_df, n_steps = NULL) {
    if (!is.null(n_steps)) {
        n_steps = as.integer(n_steps)
        if (is.na(n_steps) || n_steps < 1L) stop("n_steps must be >= 1")
    }

    vert_top_sort = topological.sort(graph, mode = "out") %>% as_ids
    n_vert = length(vert_top_sort)
    vert_idx = seq_len(n_vert)
    names(vert_idx) = vert_top_sort

    edges_data = as_data_frame(graph, what = "edges") %>%
        select(from, to, fix_prob_norm)
    edge_from_idx = unname(vert_idx[edges_data$from])
    edge_to_idx   = unname(vert_idx[edges_data$to])
    edge_prob     = edges_data$fix_prob_norm

    start_prob_df = start_prob_df %>% filter(v %in% vert_top_sort)
    if (nrow(start_prob_df) == 0) stop("no empirical start states found in graph")

    current = numeric(n_vert)
    current[unname(vert_idx[start_prob_df$v])] = start_prob_df$start_prob / sum(start_prob_df$start_prob)
    visits = numeric(n_vert)

    step_i = 0L
    repeat {
        step_i = step_i + 1L
        if (!is.null(n_steps) && step_i > n_steps) break
        next_prob = numeric(n_vert)

        for (i in seq_along(edge_prob)) {
            next_prob[edge_to_idx[i]] = next_prob[edge_to_idx[i]] + current[edge_from_idx[i]] * edge_prob[i]
        }

        if (sum(next_prob) == 0) break
        visits  = visits + next_prob
        current = next_prob
    }

    data.frame(v = vert_top_sort, sum_prob = visits) %>%
        filter(sum_prob > 0) %>%
        mutate(sum_prob = sum_prob / sum(sum_prob))
}

count_visits_aa = function(path_walks, graph, nuc_to_aa) {
    walks   = readRDS(path_walks)
    edge_df = E(graph) %>% es_dt %>% select(edge, to)
    data.table(edge = lapply(walks, as_ids) %>% unlist) %>%
        left_join(edge_df, by = "edge") %>%
        .[, .(n = .N), by = to] %>%
        setnames("to", "v") %>%
        left_join(nuc_to_aa, by = "v") %>%
        group_by(aa) %>%
        summarise(n = sum(n)) %>%
        rename(v = aa)
}

# --- notebook cell 2
walks_nuc_path = sprintf("%s/walks_nuc_N1e8_from_0.1lowest_balanced_100k.rds", out_path)

graph_nuc = readRDS(sprintf("%s/graph_for_simul_nuc_N1e8.rds", graph_path)) %>%
    break_cycles()

nuc_to_aa = import_network() %>% V %>% vs_dt %>% select(v = name, aa)

start_prob_nuc = get_empirical_start_probs(walks_nuc_path, graph_nuc)

prob_nuc_aa = compute_expected_visits_from_probs(graph_nuc, start_prob_nuc) %>%
    left_join(nuc_to_aa, by = "v") %>%
    group_by(aa) %>%
    summarise(sum_prob = sum(sum_prob)) %>%
    rename(v = aa)

sim_nuc_aa = count_visits_aa(walks_nuc_path, graph_nuc, nuc_to_aa)

# --- notebook cell 3
get_vs_data_de() %>% rename(v = aa) %>% group_by(v) %>%
    summarise(abundance = n(), fitness = mean(Fitness)) %>%
    mutate(size_cut = cut(abundance, breaks = c(1, 7, 31, 72))) -> aa_size

prob_nuc_aa %>%
    left_join(sim_nuc_aa, by = "v") %>%
    mutate(n_norm = n / sum(n, na.rm = TRUE)) %>%
    left_join(aa_size, by = "v") -> findability

# --- notebook cell 4
findability %>%
    ggplot(aes(x = sum_prob, y = n_norm)) +
    geom_point(shape = 16, size = 0.6, alpha = 0.8) +
    geom_abline(intercept = 0, slope = 1, color = "blue") +
    scale_x_log10(labels = scales::label_log()) +
    scale_y_log10(labels = scales::label_log()) +
    xlab("Encounter probability\nrecursive algorithm (log10)") +
    ylab("Encounter frequency normalized\nadaptive walks (log10)") +
    theme_linedraw2()

# --- notebook cell 5
ggsave(
    sprintf("figures/fig4c_phenotype_findability_recursive_nuc.pdf"),
    width = 2.9, height = 2.7)
ggsave(
    sprintf("figures/fig4c_phenotype_findability_recursive_nuc.png"),
    width = 2.9 , height = 2.7)

# Fig. 4C: agreement between recursive model and simulations
print(cor.test(findability$sum_prob, findability$n_norm, method = "spearman", exact = FALSE))
cat("phenotypes:", nrow(findability), " visited in simulations:", sum(!is.na(findability$n)), "\n")

# --- notebook cell 6
graph_landscape <- readRDS("out_data/03.compare_aa_langscape_de/graph_nuc.rds")

# Count one-step, nonsynonymous uphill edges by destination phenotype.
incoming_edges <- E(graph_landscape) %>% es_dt() %>%
    filter(aa_from != aa_to, Fitness_from < Fitness_to) %>%
    count(aa_to, name = "incom_degree") %>%
    rename(aa = aa_to)

# --- notebook cell 7
findability %>%
    filter(v %in% c("MEM", "LEM", "LEL")) %>%
    left_join(incoming_edges, by = c("v" = "aa")) %>%
    mutate(incom_degree = coalesce(incom_degree, 0L))

# --- notebook cell 8
findability  %>% 
filter(v %in% c("MEM","LEM","LEL"))  %>% pull(sum_prob)  %>% sprintf("%f",.)

# --- notebook cell 10
findability  %>% 
filter(v %in% c("LEL","LEM"))

# --- notebook cell 12
findability  %>% 
filter(v %in% c("KEM"))

# --- notebook cell 19
degree_data <- incoming_edges %>%
    left_join(findability, by = c("aa" = "v"))

degree_data %>% head()
degree_data %>% dim()

# --- notebook cell 20
p_degree_abundance <- degree_data  %>% 
ggplot(aes(y=incom_degree, x= abundance))+
geom_point(alpha=0.25,position = position_jitter(width = 0.02,h=0))+
scale_x_log10()+
scale_y_log10()+
geom_smooth(method = 'lm')+
xlab("Phenotype abundance")+
ylab("# incoming single-step paths")+
theme_linedraw2()

p_degree_abundance

# --- notebook cell 21
degree_data  %>% pull(incom_degree)  %>% sd

# --- notebook cell 22
ggsave(sprintf("figures/figS6_incoming_paths_vs_abundance.pdf"), p_degree_abundance, width = 2.9, height = 2.7)
ggsave(sprintf("figures/figS6_incoming_paths_vs_abundance.png"), p_degree_abundance, width = 2.9, height = 2.7, dpi = 300)

# --- notebook cell 24
cor.test(degree_data$incom_degree,degree_data$sum_prob, method = 'spearman')

# --- notebook cell 26
summary(lm(log10(incom_degree) ~ log10(abundance),data = degree_data))
