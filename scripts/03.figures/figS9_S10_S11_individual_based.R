# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. S9 (abundance vs encounter frequency, individual-based simulations), Fig. S10 / S11 (Spearman rho of abundance / fitness vs encounter frequency across N and Nmu).
# Code from 06.individual_based_simul_de/figure_abundance_ep_slope.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/figS9_S10_S11_individual_based.R > stats/figS9_S10_S11_individual_based.txt

# --- notebook cell 1
suppressMessages({
  library(tidyverse)
  library(data.table)
  if (requireNamespace('svglite', quietly = TRUE)) library(svglite)
})

svg_device <- if (requireNamespace('svglite', quietly = TRUE)) svglite::svglite else grDevices::svg

pdf(NULL)  # no Rplots.pdf; figures are written with ggsave
project_dir <- "out_data"
base_dir <- "out_data/06.individual_based_simul_de"
out_path <- "figures"
dir.create("stats", showWarnings = FALSE)

theme_linedraw2 <- function(...) {
  theme_linedraw(...) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(color = 'black'),
      panel.grid = element_line(color = 'grey')
    )
}

fig <- function(width, height) {
  options(repr.plot.width = width, repr.plot.height = height)
}

get_vs_data_de <- function() {
  readRDS(file.path(project_dir, '00.make_network', 'vertices_metadata_de.RDS'))
}

cat('project_dir:', project_dir, '\n')
cat('base_dir:', base_dir, '\n')

# --- notebook cell 2
time_files <- Sys.glob(file.path(base_dir, 'simulations', '*_time.rds'))
if (length(time_files) == 0) {
  stop('No *_time.rds files found in ', file.path(base_dir, 'simulations'))
}

message('Loading ', length(time_files), ' simulation threshold files ...')
time_raw <- time_files %>%
  lapply(readRDS) %>%
  rbindlist() %>%
  mutate(genotype_ind = as.integer(genotype_ind))

geno_map <- read_csv(
  file.path(base_dir, 'genotype_ind_to_sv.csv'),
  show_col_types = FALSE
)

time_sv <- time_raw %>%
  left_join(geno_map, by = 'genotype_ind')

starts <- unique(time_sv$start)

aa_size_cut <- get_vs_data_de() %>%
  group_by(aa) %>%
  summarize(fitness = mean(m), n_codons = n(), .groups = 'drop') %>%
  filter(!str_detect(aa, fixed('*'))) %>%
  filter(str_sub(aa, 2, 2) %in% c('D', 'E')) %>%
  mutate(size_cut = cut(n_codons, breaks = c(1, 7, 31, 72))) %>%
  select(aa, fitness, n_codons, size_cut)

aa_starts <- get_vs_data_de() %>%
  filter(name %in% starts) %>%
  pull(aa) %>%
  unique() %>%
  intersect(aa_size_cut$aa)

conditions_df <- time_sv %>%
  select(pop_size, mut) %>%
  distinct()

n_sims_cond <- time_sv %>%
  group_by(pop_size, mut) %>%
  summarize(n_sims = n_distinct(simulation_id), .groups = 'drop')

aa_all <- aa_size_cut %>%
  filter(!aa %in% aa_starts) %>%
  pull(aa)

condition_aa_grid <- expand_grid(conditions_df, aa = aa_all)

cat('Conditions:', nrow(conditions_df), '\n')
cat('Viable phenotypes after excluding starts:', length(aa_all), '\n')

# --- notebook cell 3
# First generation a phenotype crosses 10% in each simulation.
discovery <- time_sv %>%
  filter(start != SV) %>%
  filter(aa %in% aa_size_cut$aa) %>%
  filter(!aa %in% aa_starts) %>%
  group_by(pop_size, mut, simulation_id, aa) %>%
  summarize(first_disc = min(gen), .groups = 'drop')

# Encounter frequency by 20,000 generations.
findability_full <- condition_aa_grid %>%
  left_join(
    discovery %>%
      group_by(pop_size, mut, aa) %>%
      summarize(n_disc = n(), .groups = 'drop'),
    by = c('pop_size', 'mut', 'aa')
  ) %>%
  mutate(n_disc = replace_na(n_disc, 0L)) %>%
  left_join(n_sims_cond, by = c('pop_size', 'mut')) %>%
  left_join(aa_size_cut, by = 'aa') %>%
  mutate(
    Nu = pop_size * mut,
    EP = n_disc / n_sims
  )

write_csv(
  findability_full,
  'stats/figS9_abundance_ep_data.csv'
)

print(findability_full %>%
  count(pop_size, mut, Nu, n_sims) %>%
  arrange(pop_size, mut))

# --- notebook cell 4
format_p <- function(p) {
  if (p == 0) {
    '< 2.2e-16'
  } else if (p < 0.001) {
    formatC(p, format = 'e', digits = 1)
  } else {
    as.character(signif(p, 2))
  }
}

bootstrap_spearman_ci <- function(x, y, n_boot = 2000, conf = 0.95) {
  ok <- complete.cases(x, y)
  x <- x[ok]
  y <- y[ok]
  n <- length(x)
  boot_rho <- replicate(n_boot, {
    idx <- sample.int(n, n, replace = TRUE)
    suppressWarnings(cor(x[idx], y[idx], method = 'spearman'))
  })
  alpha <- (1 - conf) / 2
  quantile(boot_rho, probs = c(alpha, 1 - alpha), na.rm = TRUE, names = FALSE)
}

set.seed(123)

data_cor <- findability_full %>%
  group_by(pop_size, mut, Nu) %>%
  summarize(
    cor_test = list(suppressWarnings(cor.test(n_codons, n_disc + 1, method = 'spearman', exact = FALSE))),
    cor_ci = list(bootstrap_spearman_ci(n_codons, n_disc + 1)),
    n_phenotypes = n(),
    .groups = 'drop'
  ) %>%
  mutate(
    rho = map_dbl(cor_test, ~ unname(.x$estimate)),
    rho_lci = map_dbl(cor_ci, 1),
    rho_uci = map_dbl(cor_ci, 2),
    p_value = map_dbl(cor_test, 'p.value'),
    p_label = if_else(p_value == 0, 'p < 2.2e-16', sprintf('p = %s', map_chr(p_value, format_p))),
    label = sprintf('\u03c1 = %.2f\n%s', rho, p_label)
  )


p_abundance_ep <- findability_full %>%
  ggplot(aes(x = n_codons, y = n_disc + 1)) +
  geom_point(
    color = 'black',
    alpha = 0.45,
    size = 1.4,
    shape = 16,
    position = position_jitter(width = 0.02, height = 0)
  ) +
  geom_smooth(
    method = 'lm',
    se = FALSE,
    color = 'red',
    linewidth = 0.8
  ) +
  geom_text(
    data = data_cor,
    aes(x = 2, y = Inf, label = label),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 1.20,
    color = 'blue',
    size = 3.0,
    fontface = 'bold',
    lineheight = 0.9
  ) +
  facet_grid(
    sprintf('N = %s', pop_size) ~ sprintf('N\u00b5 = %g', Nu)
  ) +
  scale_x_log10(breaks = c(3, 10, 30), labels = c('3', '10', '30')) +
  scale_y_log10(
    breaks = c(1, 10, 100, 1000),
    labels = c('1', '10', '100', '1000')
  ) +
  xlab('Phenotype abundances') +
  ylab('Encounter frequency\n(# populations with phenotype >10%)') +
  theme_linedraw2(base_size = 15) +
  theme(
    strip.text = element_text(size = 12),
    axis.title = element_text(size = 16)
  )

p_abundance_ep

# --- notebook cell 5
ggsave(
  file.path(out_path, 'figS9_abundance_vs_encounter_frequency.pdf'),
  p_abundance_ep,
  width = 7,
  height = 6,
  device = cairo_pdf
)

ggsave(
  file.path(out_path, 'figS9_abundance_vs_encounter_frequency.png'),
  p_abundance_ep,
  width = 7,
  height = 6,
  dpi = 300
)

ggsave(
  file.path(out_path, 'figS9_abundance_vs_encounter_frequency.svg'),
  p_abundance_ep,
  width = 7,
  height = 6,
  device = svg_device
)

cat('Saved:\n')
cat(file.path(out_path, 'figS9_abundance_vs_encounter_frequency.pdf'), '\n')
cat(file.path(out_path, 'figS9_abundance_vs_encounter_frequency.png'), '\n')
cat(file.path(out_path, 'figS9_abundance_vs_encounter_frequency.svg'), '\n')
cat('stats/figS9_abundance_ep_data.csv', '\n')

# --- notebook cell 7
data_cor_fitness <- findability_full %>%
  group_by(pop_size, mut, Nu) %>%
  summarize(
    cor_test = list(suppressWarnings(cor.test(fitness, n_disc + 1, method = 'spearman', exact = FALSE))),
    cor_ci = list(bootstrap_spearman_ci(fitness, n_disc + 1)),
    n_phenotypes = n(),
    .groups = 'drop'
  ) %>%
  mutate(
    rho = map_dbl(cor_test, ~ unname(.x$estimate)),
    rho_lci = map_dbl(cor_ci, 1),
    rho_uci = map_dbl(cor_ci, 2),
    p_value = map_dbl(cor_test, 'p.value'),
    p_label = if_else(p_value == 0, 'p < 2.2e-16', sprintf('p = %s', map_chr(p_value, format_p))),
    label = sprintf('\u03c1 = %.2f\n%s', rho, p_label)
  )


p_fitness_ep <- findability_full %>%
  ggplot(aes(x = fitness, y = n_disc + 1)) +
  geom_point(
    color = 'black',
    alpha = 0.45,
    size = 1.4,
    shape = 16,
    position = position_jitter(width = 0.02, height = 0)
  ) +
  geom_smooth(
    method = 'lm',
    se = FALSE,
    color = 'red',
    linewidth = 0.8
  ) +
  geom_text(
    data = data_cor_fitness,
    aes(x = -Inf, y = Inf, label = label),
    inherit.aes = FALSE,
    hjust = -0.05,
    vjust = 1.20,
    color = 'blue',
    size = 3.0,
    fontface = 'bold',
    lineheight = 0.9
  ) +
  facet_grid(
    sprintf('N = %s', pop_size) ~ sprintf('N\u00b5 = %g', Nu)
  ) +
  scale_y_log10(
    breaks = c(1, 10, 100, 1000),
    labels = c('1', '10', '100', '1000')
  ) +
  xlab('Fitness') +
  ylab('Encounter frequency\n(# populations with phenotype >10%)') +
  theme_linedraw2(base_size = 15) +
  theme(
    strip.text = element_text(size = 12),
    axis.title = element_text(size = 16)
  )

p_fitness_ep

# --- notebook cell 10
rho_palette <- c('0.01' = 'skyblue3', '0.1' = 'blue', '1' = 'darkblue')

rho_abundance_by_N <- data_cor %>%
  mutate(
    N = factor(pop_size, levels = sort(unique(pop_size))),
    Nu_label = factor(as.character(Nu), levels = c('0.01', '0.1', '1'))
  )

rho_fitness_by_N <- data_cor_fitness %>%
  mutate(
    N = factor(pop_size, levels = sort(unique(pop_size))),
    Nu_label = factor(as.character(Nu), levels = c('0.01', '0.1', '1'))
  )

spearman_condition_table <- bind_rows(
  rho_abundance_by_N %>% mutate(variable = 'abundance'),
  rho_fitness_by_N %>% mutate(variable = 'fitness')
) %>%
  transmute(
    variable,
    pop_size,
    mut,
    Nu,
    n_phenotypes,
    rho,
    rho_lci,
    rho_uci,
    p_value,
    p_label
  ) %>%
  arrange(variable, pop_size, mut)

print(spearman_condition_table %>%
  mutate(
    across(c(rho, rho_lci, rho_uci), ~ round(.x, 3)),
    p_value = signif(p_value, 3)
  ), n = Inf, width = Inf)

rho_position <- position_dodge(width = 0.25)


p_rho_abundance_N <- rho_abundance_by_N %>%
  ggplot(aes(x = N, y = rho, color = Nu_label, group = Nu_label)) +
  geom_hline(yintercept = 0, linetype = 'dashed', color = 'grey60', linewidth = 0.4) +
  geom_errorbar(aes(ymin = rho_lci, ymax = rho_uci), width = 0.12, linewidth = 0.5, position = rho_position) +
  geom_point(size = 2.4, position = rho_position) +
  geom_line(linewidth = 0.7, position = rho_position) +
  scale_color_manual(values = rho_palette, name = 'N\u00b5') +
  # ylim(-1, 1) +
  xlab('N') +
  ylab('Spearman \u03c1') +
  ggtitle('Abundance vs encounter frequency') +
  theme_linedraw2(base_size = 11)



p_rho_fitness_N <- rho_fitness_by_N %>%
  ggplot(aes(x = N, y = rho, color = Nu_label, group = Nu_label)) +
  geom_hline(yintercept = 0, linetype = 'dashed', color = 'grey60', linewidth = 0.4) +
  geom_errorbar(aes(ymin = rho_lci, ymax = rho_uci), width = 0.12, linewidth = 0.5, position = rho_position) +
  geom_point(size = 2.4, position = rho_position) +
  geom_line(linewidth = 0.7, position = rho_position) +
  scale_color_manual(values = rho_palette, name = 'N\u00b5') +
  # ylim(-1, 1) +
  xlab('N') +
  ylab('Spearman \u03c1') +
  ggtitle('Fitness vs encounter frequency') +
  theme_linedraw2(base_size = 11)

p_rho_fitness_N

# --- notebook cell 11
ggsave(
  file.path(out_path, 'figS10_abundance_ep_spearman_by_N.pdf'),
  p_rho_abundance_N,
  width = 4,
  height = 3,
  device = cairo_pdf
)

ggsave(
  file.path(out_path, 'figS10_abundance_ep_spearman_by_N.png'),
  p_rho_abundance_N,
  width = 4,
  height = 3,
  dpi = 300
)

ggsave(
  file.path(out_path, 'figS10_abundance_ep_spearman_by_N.svg'),
  p_rho_abundance_N,
  width = 4,
  height = 3,
  device = svg_device
)

ggsave(
  file.path(out_path, 'figS11_fitness_ep_spearman_by_N.pdf'),
  p_rho_fitness_N,
  width = 4,
  height = 3,
  device = cairo_pdf
)

ggsave(
  file.path(out_path, 'figS11_fitness_ep_spearman_by_N.png'),
  p_rho_fitness_N,
  width = 4,
  height = 3,
  dpi = 300
)

ggsave(
  file.path(out_path, 'figS11_fitness_ep_spearman_by_N.svg'),
  p_rho_fitness_N,
  width = 4,
  height = 3,
  device = svg_device
)

write_csv(
  spearman_condition_table,
  'stats/figS10_S11_ep_spearman_by_N.csv'
)

cat('Saved:\n')
cat(file.path(out_path, 'figS10_abundance_ep_spearman_by_N.pdf'), '\n')
cat(file.path(out_path, 'figS10_abundance_ep_spearman_by_N.png'), '\n')
cat(file.path(out_path, 'figS10_abundance_ep_spearman_by_N.svg'), '\n')
cat(file.path(out_path, 'figS11_fitness_ep_spearman_by_N.pdf'), '\n')
cat(file.path(out_path, 'figS11_fitness_ep_spearman_by_N.png'), '\n')
cat(file.path(out_path, 'figS11_fitness_ep_spearman_by_N.svg'), '\n')
cat('stats/figS10_S11_ep_spearman_by_N.csv', '\n')
