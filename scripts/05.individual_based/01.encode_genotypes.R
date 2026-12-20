# Author: Andrei Papkou (aapsonn@gmail.com)
# Individual-based simulations, step 1: fitness of all 4^9 genotypes (D/E landscape; others fitness 0),
# nucleotides encoded 0-3 for simuPOP. Writes out_data/06.individual_based_simul_de/fitness_all_decoded_de.csv
# Code from 06.individual_based_simul_de/00.encode_genotypes_atcg.r.
# Run from the repository root:  Rscript scripts/05.individual_based/01.encode_genotypes.R

options(warn = -1)

suppressMessages({
    library(Biostrings)
    library(tidyverse)
    library(data.table)
})


suppressMessages({
    source("lib/import_networks.R")
})


get_code() %>% rename(aa1 = aa, codon1 = codon) %>%
    cross_join(.,
        get_code() %>% rename(aa2 = aa, codon2 = codon)) %>%
    cross_join(., get_code() %>% rename(aa3 = aa, codon3 = codon)) %>% 
    mutate(SV = paste0(codon1, codon2, codon3,sep="")) %>%
    mutate(aa = paste0(aa1, aa2, aa3,sep="")) %>% 
    arrange(SV) -> gcode


fitness_data_de = get_lib_data_de() %>% select(SV, fitness = Fitness)
        

data = full_join(gcode,fitness_data_de, by="SV") 

data$fitness[is.na(data$fitness)] = log(0)


data %>% 
    select(fitness,aa,SV) %>% 
    separate(col=SV,sep="", remove=F,
        into = sprintf("p%02.0f",c(0:9))) %>%select(!c(p00)) %>% 
    mutate_at(vars(p01:p09),
              function(x) case_when( 
                        x=="A" ~ 0,
                        x=="C" ~ 1,
                        x=="G" ~ 2,
                        x=="T" ~ 3)) -> data



data$fitness = exp(data$fitness)

print(dim(data))

write.csv(data, file = "out_data/06.individual_based_simul_de/fitness_all_decoded_de.csv", quote = F, row.names = F)

