# Author: Andrei Papkou (aapsonn@gmail.com)
# Fig. 4B (N = 1,000) and Fig. S5 (N = 10 ... 10,000): encounter frequency of the frequent phenotype in the one-step model (Kimura fixation probabilities; no input data).
# Code from 10.theory_graphs/01.plot_graphs.ipynb.
# Run from the repository root:  Rscript scripts/03.figures/fig4b_figS5_one_step_model.R > stats/fig4b_figS5_one_step_model.txt

# --- notebook cell 1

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

# suppressMessages({
#     library(foreach)
#     library(doParallel)
#     #library(BiocParallel)
# })

#  cl <- makeCluster(12)
#  registerDoParallel(cl)
# create out paths and dirs
out_path <- "figures"

# --- notebook cell 2
kimura.fp = function (s,N){
    (1-exp(-2*s))/(1-exp(-2*N*s)) 
} 
N=10^8
s1 = seq(0.01, 0.5,0.01)

# --- notebook cell 4

F_A = function(sa,sb,na, N=10^8){
    pa = kimura.fp (sa,N)
    pb = kimura.fp (sb,N)
   na*pa/(na*pa+pb)
}

# --- notebook cell 8
# y axis s_b/s_a ; x axis n_a
s_b =c(0.005, 0.05,0.5, 1)
s_ratio = c(1:100)
n_a =c(1:100)
N_e=c(10,100,1000, 10000)
expand_grid (s_ratio = s_ratio, n = n_a, N=N_e, s_b=s_b) %>% 
    mutate (s_a = s_b/s_ratio) %>%
    mutate (F_A = F_A(s_a, s_b, n, N=N)) -> sim2
print(dim(sim2))

# --- notebook cell 12
library(ggtext)


p_theory_graphs_big <- ggplot(sim2, aes(x=n, y=s_ratio, fill=F_A,z=F_A)) +
    geom_raster() +
     geom_contour(color = "white", breaks = c(0.25,0.75), linewidth = 0.4, linetype=2) +
     geom_contour(color = "white", breaks = c(0.5), linewidth = 0.8, linetype=1) +
      scale_fill_viridis_c(option="H",direction=-1, name = "Encounter<br>frequency<i>E</i><sub>F</sub>") +
    theme_minimal() +
    labs(
      x = "Phenotype abundance ratio (<i>#Frequent / #Rare</i>)",
      y = "Fitness ratio <i>s</i><sub>R</sub>/<i>s</i><sub>F</sub>"
    ) +
     facet_grid(
       N ~ s_b,
       labeller = labeller(
         N = function(x) paste0("<i>N</i><sub>e</sub> = ", x),
         s_b = function(x) paste0("<i>s</i><sub>R</sub> = ", x)
       )
     ) +
    theme(
      legend.position = "right",
      axis.title.x = element_markdown(hjust = 0.5),
      axis.title.y = element_markdown(hjust = 0.5),
      legend.title = element_markdown(hjust = 0),
      strip.text.x = element_markdown(),
      strip.text.y = element_markdown()
    )

p_theory_graphs_big

# --- notebook cell 13
ggsave(sprintf("%s/figS5_one_step_model_all_N.pdf", out_path), p_theory_graphs_big, width = 8, height = 7)
ggsave(sprintf("%s/figS5_one_step_model_all_N.png", out_path), p_theory_graphs_big, width = 8, height = 7, dpi = 300)
ggsave(sprintf("%s/figS5_one_step_model_all_N.svg", out_path), p_theory_graphs_big, width = 8, height = 7)

# --- notebook cell 15 (without the marker point)
sim2  %>% filter(N == 1000) %>% filter(s_b != 1) %>% 
  
ggplot( aes(x = n, y = s_ratio, fill = F_A, z = F_A)) +
  geom_raster() +
  geom_contour(color = "white", breaks = c(0.25, 0.75), linewidth = 0.4, linetype = 2) +
  geom_contour(color = "white", breaks = c(0.5), linewidth = 0.8, linetype = 1) +
  scale_fill_viridis_c(option = "H", direction = -1) +
  theme_minimal() +
  coord_equal() +
  labs(
    x    = "Phenotype abundance ratio (<i>#Frequent / #Rare</i>)",
    y    = "Fitness ratio <i>s</i><sub>R</sub>/<i>s</i><sub>F</sub>",
    fill = "Encounter<br>frequency<i>E</i><sub>F</sub>"
  ) +
  facet_grid(
    ~ s_b,
    labeller = labeller(
      s_b = function(x) paste0("<i>s</i><sub>R</sub> = ", x)
    )
  ) +
  theme(
    legend.position = "right",
    axis.title.x = element_markdown(hjust = 0),
    axis.title.y = element_markdown(hjust = 0),
    legend.title = element_markdown(hjust = 0),
    strip.text.x = element_markdown(),
  )

# --- notebook cell 17
ggsave(sprintf("%s/fig4b_one_step_model_N1000.pdf", out_path), width = 6, height = 2)
ggsave(sprintf("%s/fig4b_one_step_model_N1000.png", out_path), width = 6, height = 2)
