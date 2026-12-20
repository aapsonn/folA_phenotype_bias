# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. S3: absolute fitness effect of synonymous and nonsynonymous single-nucleotide substitutions (main histogram + inset).
# Code from 01.fitness_effect_distr/03.in_the_graph_dist_1de.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/figS3_fitness_effects.R > stats/figS3_fitness_effects.txt

# set enviroment

options(warn = -1)
pdf(NULL)  # no Rplots.pdf; figures are written with ggsave

suppressMessages({
    library(tidyverse)
    library(cowplot)
})

suppressMessages({
    # common libraries
    source("lib/plotting_helpers.R")
#    source("../lib/helpers.R")
    # local libraries
     source("lib/import_networks.R")
     source("lib/analyse_networks.R")
})


G1 = import_network_de()
data = G1 %>% E %>% es_dt

table(data$aa_change_chr)

data %>%  group_by(aa_change_chr) %>% 
summarise(mean(Fitness_diff), sd(Fitness_diff), median(Fitness_diff),  IQR(Fitness_diff),n())

wilcox.test(Fitness_diff ~ aa_change_chr, data = data)
# data %>%  filter(aa_change_chr=="syn") %>% pull(Fitness_diff)
# data %>%  filter(aa_change_chr=="nonsyn") %>% pull(Fitness_diff)

data %>% 
    mutate(Fitness_diff =  Fitness_to - Fitness_from) -> data_to_plot2

median_cut_off = data %>% filter(aa_change_chr == "syn") %>% pull(Fitness_diff) %>% median

median_cut_off

data_to_plot2 %>% group_by(aa_change_chr) %>%
        summarise(
            mean(Fitness_diff),
            median(Fitness_diff),
            sd(Fitness_diff),
            IQR(Fitness_diff),
            )

p_main <- data_to_plot2 %>% 
    ggplot(aes(x=Fitness_diff,fill=aa_change_chr))+
    geom_histogram(binwidth=0.01)+
    #geom_histogram(bins=100,position = position_identity())+
    scale_fill_manual(values=c("firebrick2","steelblue2"),labels=c("nonsynonymous","synonymous"),name="Substitution")+
    ylab("Count")+
    xlab("Absolute fitness effect of single nucleotide substuitution")+
    theme_linedraw2()


p_inset <- data_to_plot2 %>% 
    ggplot(aes(x=Fitness_diff,fill=aa_change_chr))+
    geom_histogram(binwidth=0.01)+
    #geom_histogram(bins=100,position = position_identity())+
    scale_fill_manual(values=c("firebrick2","steelblue2"),labels=c("nonsynonymous","synonymous"),name="Substitution")+
    geom_vline(xintercept = 0.06,color = "black")+
    ylab("Count")+
    xlab("Absolute fitness effect of single nucleotide substuitution")+
    coord_cartesian(xlim=c(0,0.2))+
    theme_linedraw2(base_size=11)+
    theme(legend.position = "none",axis.title=element_blank())

# inset placed in the upper right of the main panel
p_s3 <- ggdraw(p_main) + draw_plot(p_inset, x = 0.37, y = 0.43, width = 0.33, height = 0.52)
ggsave("figures/figS3_fitness_effects.pdf", p_s3, width=5.5, height = 2.2)
ggsave("figures/figS3_fitness_effects.png", p_s3, width=5.5, height = 2.2, dpi = 300)
