# Author: Andrei Papkou (aapsonn@gmail.com)
# Summarise raw simuPOP output of one condition: first generation at which each genotype reaches a frequency >= 10%
# in each population. Run in ~/simul_test on the cluster, e.g.:  Rscript calculate_10_fix_freq.r --folder n1000m1e-3 --pop_size 1000 --mut 1e-3
# Writes <folder>_time.rds (used by scripts/03.figures/figS9_S10_S11_individual_based.R).
library(pracma)
library(tidyverse)
library(data.table)
library(argparse)

# define arguments folder path, pop size and mutation rate
parser = ArgumentParser()
parser$add_argument("--folder", type="character", help="folder path",default=NULL)
parser$add_argument("--pop_size", type="integer", help="population size")
parser$add_argument("--mut", type="numeric", help="mutation rate")

# parse arguments

args = parser$parse_args()
pop_size = args$pop_size
mut = args$mut

if(is.null(args$folder)){
    args$folder = sprintf("n%sm%s",pop_size,mut)
} else {
    folder = args$folder
}

# define functions
calculate_time= function(file){ 

# load data
data = read_csv(file,col_types="cdcdd")  

# determine pop size and pop freq
pop_size = data$count %>% max 
data %>% mutate(freq = count/pop_size) %>%
filter(freq >= 0.1)%>%
group_by (genotype_ind) %>%
filter(gen == min(gen)) -> res
res

}


calculate_time_folder = function(folder =sprintf("n%sm%s",pop_size,mut), pop_size , mut){


Sys.glob(paste0(folder,"/*_haplonum.csv")) -> files

lapply(files, calculate_time) -> list_results


list_results = Filter(Negate(is.null), list_results)

rbindlist(list_results) %>% 
     mutate (pop_size = pop_size, mut = mut) -> results

results


}

calculate_time_folder(folder = folder, pop_size = pop_size, mut = mut) -> results

saveRDS(results, file = paste0(args$folder,"_time.rds"))


