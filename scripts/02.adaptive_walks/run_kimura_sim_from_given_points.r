#!/usr/bin/env Rscript
# Author: Andrei Papkou (aapsonn@gmail.com)
# Step 5. Adaptive walks (random edge walks with Kimura transition probabilities). See 02.run_walks.sh.
library("argparse")
library("dplyr")


parser <- ArgumentParser(description='Process some integers')

parser$add_argument('--graph', dest='graph', help='graph for simulation',type="character",metavar='FILE')
parser$add_argument('--out', dest='out', help='output path for RDS file containing adaptive walks',type="character",metavar='FILE')
parser$add_argument('--n', dest='n_walks', help='number of walks per thread',type="integer",metavar='INT')
parser$add_argument('--t', dest='Ncore', help='number of threads',type="integer",metavar='INT',default=1)
parser$add_argument('--seed', dest='seed', help='random seed to chose variants',type="integer",metavar='INT',default=123)
parser$add_argument('--start', dest='start', help='rds file: starting genotypes',type="character",metavar='FILE')

args = parser$parse_args()

print(args)

suppressPackageStartupMessages(library(igraph))
suppressPackageStartupMessages(library(foreach))
suppressPackageStartupMessages(library(doParallel))


## function to get peaks
get_peaks <- function(obj) {
 if (class(obj) == "igraph") {
        V(obj)[which(degree(obj, mode = "out") == 0)]
    } else {
        stop("Object is not graph or list of graphs")
    }
}


# function to split vectors in chuncks
chunk2 <- function(x,n) split(x, cut(seq_along(x), n, labels = FALSE))

set.seed(args$seed)
# sample start position
graph <- readRDS(args$graph)
start <- readRDS(args$start)

V(graph) [ setdiff(V(graph),get_peaks(graph))] %>%  
{data.frame(aa=paste(.$aa1_1,.$aa2_1,.$aa3_1,sep=""),name=.$name)} %>%
    filter(name %in% start) %>% 
     group_by(aa) %>% 
     slice_sample(n= (args$n_walks * args$Ncore)/n_groups(.),replace = T) %>% 
  pull(name) %>% {sample(x=.,size = args$n_walks * args$Ncore,replace=F)} -> rand_sample


print(sprintf("number of unique rand positions %s",n_distinct(rand_sample)))

print(head(ftable(rand_sample),20))


# head(rand_sample)


# split vector into list of vectors
if (args$Ncore > 1) {
  rand_chunk <- chunk2(rand_sample, args$Ncore)
} else {
  rand_chunk <- list(rand_sample)
}

# run simulations

fix_prob_norm = E(graph)$fix_prob_norm

if (args$Ncore > 1) {
  cl <- makeCluster(args$Ncore)
  registerDoParallel(cl)
}

res <- foreach(
    i = c(1:args$Ncore),
    .packages = "igraph",
    .combine = "c"
  ) %dopar% {
    lapply(rand_chunk[[i]],
      random_edge_walk,
      graph = graph,
      steps = 50,
      mode = "out",
      stuck = "return",
      weights = fix_prob_norm
    )}

saveRDS(res, args$out)