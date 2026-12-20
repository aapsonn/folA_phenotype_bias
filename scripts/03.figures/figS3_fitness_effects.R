# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. S3: absolute fitness effect of synonymous and nonsynonymous single-nucleotide substitutions (main histogram + inset).
# Code from 01.fitness_effect_distr/03.in_the_graph_dist_1de.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/figS3_fitness_effects.R > stats/figS3_fitness_effects.txt

# --- notebook cell 0
# set enviroment

options(warn = -1)
pdf(NULL)  # no Rplots.pdf; figures are written with ggsave

suppressMessages({
    library(Biostrings)
    library(tidyverse)
    library(data.table)
    library(igraph)
})

suppressMessages({
    # common libraries
    source("lib/save_read_fast.R")
    source("lib/plotting_helpers.R")
#    source("../lib/helpers.R")
    # local libraries
     source("lib/import_networks.R")
     source("lib/analyse_networks.R")
})


# --- notebook cell 1
G1 = import_network_de()
data = G1 %>% E %>% es_dt

# --- notebook cell 4
table(data$aa_change_chr)

# --- notebook cell 5
data %>%  group_by(aa_change_chr) %>% 
summarise(mean(Fitness_diff), sd(Fitness_diff), median(Fitness_diff),  IQR(Fitness_diff),n())

# --- notebook cell 6
wilcox.test(Fitness_diff ~ aa_change_chr, data = data)
# data %>%  filter(aa_change_chr=="syn") %>% pull(Fitness_diff)
# data %>%  filter(aa_change_chr=="nonsyn") %>% pull(Fitness_diff)

# --- notebook cell 7
data %>% 
    mutate (col =case_when(
            aa_change_chr == "syn" & BH>=0.05 ~ "syn, nonsign" ,
            aa_change_chr == "syn" & BH<0.05 ~ "syn, signif",
            aa_change_chr == "nonsyn" & BH>=0.05 ~ "nonsyn, nonsign",
            aa_change_chr == "nonsyn" & BH<0.05 ~ "nonsyn, signif" ),
            Fitness_diff =  Fitness_to - Fitness_from,
            sign = ifelse(BH<0.05,"sign","nonsig")) %>%
            mutate(col=fct_relevel(col,"nonsyn, signif","nonsyn, nonsign","syn, signif","syn, nonsign" )) -> data_to_plot2

xtabs(~col,data_to_plot2)
xtabs(~col,data_to_plot2) %>% prop.table()

# --- notebook cell 13
median_cut_off = data %>% filter(aa_change_chr == "syn") %>% pull(Fitness_diff) %>% median

median_cut_off

# --- notebook cell 16
data_to_plot2 %>% group_by(aa_change_chr) %>%
        summarise(
            mean(Fitness_diff),
            median(Fitness_diff),
            sd(Fitness_diff),
            IQR(Fitness_diff),
            )

# --- notebook cell 19
data_to_plot2 %>% 
    ggplot(aes(x=Fitness_diff,fill=col))+
    geom_histogram(binwidth=0.01)+
    #geom_histogram(bins=100,position = position_identity())+
    scale_fill_manual(values=c("firebrick","firebrick1","steelblue","steelblue1"),name="Substitution")+
    ylab("Count")+
    xlab("Absolute fitness effect of single nucleotide substuitution")+
    theme_linedraw2()

# --- notebook cell 20

ggsave("figures/figS3_fitness_effects.pdf",width=5.5,height = 2.2)

# --- notebook cell 21
data_to_plot2 %>% 
    ggplot(aes(x=Fitness_diff,fill=col))+
    geom_histogram(binwidth=0.01)+
    #geom_histogram(bins=100,position = position_identity())+
    scale_fill_manual(values=c("firebrick","firebrick1","steelblue","steelblue1"),name="Substitution")+
    geom_vline(xintercept = 0.06,color = "black")+
    ylab("Count")+
    xlab("Absolute fitness effect of single nucleotide substuitution")+
    coord_cartesian(xlim=c(0,0.2))+
    theme_linedraw2(base_size=11)+
    theme(legend.position = "none",axis.title=element_blank())

# --- notebook cell 22
ggsave("figures/figS3_fitness_effects_inset.pdf",width=2,height =1.35)
