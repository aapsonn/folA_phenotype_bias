# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. S12: populations in which the global peak KEM has frequency >= 10% at the end of the individual-based simulations.
# Code from 06.individual_based_simul_de/figure_kem_endpoint.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/figS12_kem_endpoint.R > stats/figS12_kem_endpoint.txt

# --- notebook cell 1
pdf(NULL)  # no Rplots.pdf
suppressMessages({library(data.table); library(ggplot2)})
d <- fread('out_data/06.individual_based_simul_de/simulations/last_gen_all.csv', colClasses = list(character = c('simulation_id', 'start')))
g <- fread('out_data/06.individual_based_simul_de/genotype_ind_to_sv.csv')
kem <- g[aa == 'KEM', genotype_ind]
stopifnot(length(kem) == 4)
p <- d[, .(kem_freq = sum(count[genotype_ind %in% kem]) / sum(count), total = sum(count)), by = .(pop_size, mut, simulation_id)]
stopifnot(all(p$total == p$pop_size))
res <- p[, .(populations = .N, kem_ge10 = sum(kem_freq >= 0.1)), by = .(pop_size, mut)]
res[, `:=`(Nu = pop_size * mut, pct = 100 * kem_ge10 / populations)]
setorder(res, pop_size, Nu)
fwrite(res, 'stats/figS12_kem_endpoint.csv')
print(res)

# --- notebook cell 2
p_kem <- ggplot(res, aes(x = factor(Nu), y = pct, fill = factor(pop_size))) +
    geom_col(position = position_dodge(width = 0.8), width = 0.75) +
    geom_text(aes(label = sprintf('%.1f', pct)), position = position_dodge(width = 0.8), vjust = -0.4, size = 3) +
    scale_fill_manual(values = c('skyblue3', 'blue', 'darkblue'), name = 'Population\nsize, N') +
    scale_y_continuous(limits = c(0, 70), expand = expansion(mult = c(0, 0.02))) +
    xlab('Mutation supply, Nµ') +
    ylab('Populations with KEM\n≥10% at the end (%)') +
    theme_linedraw(base_size = 11) +
    theme(panel.grid.major.x = element_blank(), panel.grid.minor = element_blank())
options(repr.plot.width = 4.2, repr.plot.height = 3)
p_kem

# --- notebook cell 3
ggsave('figures/figS12_kem_endpoint.png', p_kem, width = 4.2, height = 3, dpi = 300)
ggsave('figures/figS12_kem_endpoint.pdf', p_kem, width = 4.2, height = 3, device = cairo_pdf)
ggsave('figures/figS12_kem_endpoint.svg', p_kem, width = 4.2, height = 3)
