# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. 1D (fitness vs abundance), Fig. S1 (10% highest-fitness phenotypes), Fig. S2 (Spearman rho vs fitness cutoff).
# Code from 01.fitness_effect_distr/figure_fitness_vs_abundance.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/fig1d_figS1_figS2_fitness_vs_abundance.R > stats/fig1d_figS1_figS2_fitness_vs_abundance.txt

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

# --- notebook cell 1
G1 = import_network_de()

# --- notebook cell 2
aa_data = G1 %>% V %>% vs_dt2 %>%
    select(name, aa, m) %>%
    group_by(aa) %>%
    summarise(n = n(), fitness = mean(m), fitness_sd = sd(m))

# abundance vs mean fitness, all 800 phenotypes (text: rho = 0.04, p = 0.27)
print(cor.test(aa_data$fitness, aa_data$n, method = "spearman", exact = FALSE))

# --- notebook cell 3
print(aa_data  %>% 
filter(
         substr(aa,2,3) == "EM") %>%  arrange(fitness), n = Inf)

# --- notebook cell 4
mylabels = c(1, 2, 4, 8, 12, 16, 24, 32, 48, 72)
mean_point_n = c(2, 4, 8, 12, 16, 24, 32, 48, 72)

aa_data  %>% 
mutate(plot_group = 
    case_when(
         substr(aa,2,3) == "EM" ~ "Met28", 
         n == 72 ~ "72",
         TRUE ~ "")

) %>% 

ggplot(aes(y = fitness, x = log2(n))) +
    geom_text(aes(group = paste((log2(n))), label = aa,
            color =plot_group),
              position = position_dodge2(width = 0.1),
              alpha = 0.8, size = 1.8) +
    geom_point(data = aa_data %>%
                   filter(n %in% mean_point_n) %>%
                   group_by(n) %>%
                   summarise(fitness = mean(fitness), .groups = "drop"),
               aes(y = fitness, x = log2(n)),
               inherit.aes = FALSE, size = 12,shape=95,color="white") +
    geom_point(data = aa_data %>%
                   filter(n %in% mean_point_n) %>%
                   group_by(n) %>%
                   summarise(fitness = mean(fitness), .groups = "drop"),
               aes(y = fitness, x = log2(n)),
               inherit.aes = FALSE, size =8,shape=95,color="red") +
    
     geom_hline(yintercept = 1.194, color = "#0072B2", linetype = "dashed") +
    # geom_vline(xintercept = log2(72), color = "blue", linetype = "dotted") +
    scale_x_continuous(breaks = log2(mylabels), label = mylabels) +
    scale_color_manual(values=c("black","#009E73","#0072B2"))+
    xlab("Phenotype abundance") +
    ylab("Mean phenotype fitness") +
    theme_linedraw2()+
    theme(legend.position = "none")

# --- notebook cell 5
ggsave("figures/fig1d_fitness_vs_abundance.png", width = 3.5, height = 3.5)
ggsave("figures/fig1d_fitness_vs_abundance.pdf", width = 3.5, height = 3.5)

# --- notebook cell 6
mylabels = c(1, 2, 4, 8, 12, 16, 24, 32, 48, 72)
mean_point_n = c(2, 4, 8, 12, 16, 24, 32, 48, 72)

aa_data_top25 = aa_data %>%
    filter(fitness >= quantile(fitness, 0.90, na.rm = TRUE))

aa_data_top25 %>%
mutate(plot_group = 
    case_when(
         substr(aa,2,3) == "EM" ~ "Met28", 
         n == 72 ~ "72",
         TRUE ~ "")

) %>% 

    ggplot(aes(y = fitness, x = log2(n))) +
    geom_text(aes(group = paste((log2(n))), label = aa,
    color =plot_group),
              position = position_dodge2(width = 0.15),
              alpha = 0.8, size = 1.8) +
    
    scale_color_manual(values=c("black","#009E73","#0072B2"))+
    geom_hline(yintercept = 1.193, color = "#0072B2", linetype = "dashed") +
    # geom_vline(xintercept = log2(72), color = "blue", linetype = "dotted") +
    scale_x_continuous(breaks = log2(mylabels), label = mylabels) +
    # geom_smooth(se=F, method = "lm")+
    xlab("Phenotype abundance") +
    ylab("Mean phenotype fitness") +
    theme_linedraw2()+
    theme(legend.position = "none")

# --- notebook cell 7

ggsave("figures/figS1_fitness_vs_abundance_top10.png", width = 3.5, height = 3.5)
ggsave("figures/figS1_fitness_vs_abundance_top10.pdf", width = 3.5, height = 3.5)

# --- notebook cell 19
print(aa_data  %>%
pull(n)   %>% table)

# --- notebook cell 20
aa_data  %>% 
mutate(fitness_rank = rank(-fitness))  %>% 
arrange(desc(fitness)) %>% print(n = 25)

# --- notebook cell 21
aa_data  %>% 
mutate(fitness_rank = rank(-fitness))  %>% 
arrange(desc(n)) %>% print(n = 20)

# --- notebook cell 22
lapply(seq(5,95,1), function(x){
    cutoff = round(x*800/100)
    aa_data  %>% 
    mutate(fitness_rank = rank(-fitness))  %>% 
    filter(fitness_rank<cutoff)  %>% 
    summarise(
        cor = cor.test(fitness, n, method = "spearman")[['estimate']],
        cutoff = x/100)
    
})  %>% bind_rows()  %>% 
ggplot(aes(x=cutoff,y=cor))+
geom_point()+
scale_x_continuous(labels = scales::percent_format())+
xlab("Top-ranked phenotypes included")+
ylab("Spearman’s ρ \nfitness vs. abundance")+
theme_linedraw2()+
theme(axis.title.x = element_text(hjust = 1))

ggsave("figures/figS2_fitness_abundance_spearman_by_cutoff.pdf", width = 2.6, height = 2.2, device = cairo_pdf)
ggsave("figures/figS2_fitness_abundance_spearman_by_cutoff.png", width = 2.6, height = 2.2, device = png, dpi = 300)
