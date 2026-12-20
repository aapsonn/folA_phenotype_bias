# Author: Andrei Papkou (aapsonn@gmail.com)
# Step 2. Amino-acid ("equal-abundance") landscape.
# Code from 03.compare_aa_langscape_de/01.dna_vs_aa_landscape.ipynb (cells 14, 15, 18, 19, 34).
# Writes out_data/03.compare_aa_langscape_de/graph_mean_aa_any.rds
# Run from the repository root:  Rscript scripts/01.landscape/02.aa_landscapes.R

options(warn = -1)
suppressMessages({
    library(tidyverse)
    library(igraph)
    library(reshape2)
})
suppressMessages({
    source("lib/import_networks.R")
    source("lib/analyse_networks.R")
})
out_path <- "out_data/03.compare_aa_langscape_de"
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)


# amino acid landscapes
make_graph_largest_comp = function (edge_data_to_make_graph,vertices_metadata){

    all_components = graph_from_data_frame(edge_data_to_make_graph,
                            directed = TRUE,
                            vertices = vertices_metadata)


    if ( is_connected(all_components)) { return (all_components)} else {
        components = decompose(all_components)
        largest_comp = components[[which.max(sapply(components, vcount))]]
        return (largest_comp)
    }

    
}


sample_mean_codon_per_aa = function(data){

    data %>% group_by(aa,aa1,aa2,aa3) %>% summarise(Fitness = mean(Fitness)) %>% 
        select(aa,aa1,aa2,aa3,Fitness)

}


make_aa_landscape_mean_any_ignore_codon_table <- function(vs_data){
    require("stringdist")
 
    #sample one codon per aa
    aa_sample = sample_mean_codon_per_aa (vs_data) 
    aa_unique = unique(aa_sample$aa)

    ## select hamm dist 1 combinations using distance matrix 
    stringdistmatrix(aa_unique , method = "hamming") %>% as.matrix -> mymat
   
    row.names(mymat) = aa_unique 
    colnames(mymat) = aa_unique 

    melt(mymat) %>% 
        filter(value ==1) %>%
        rename(from=Var1, to=Var2, dist=value) -> dist_data

    rm(mydist,mymat)
    gc()
    
    # prepare data for landscape
    dist_data %>% 
    left_join(.,
     {aa_sample %>% 
        select(from=aa, 
               aa1_from=aa1,
               aa2_from = aa2,
               aa3_from = aa3,
               Fitness_from = Fitness)},by="from") %>%
    left_join(.,
    {aa_sample %>% 
        select(to=aa, 
               aa1_to=aa1,
               aa2_to = aa2,
               aa3_to = aa3,
               Fitness_to = Fitness)},by="to") %>%
     mutate (Fitness_diff = Fitness_to -Fitness_from) %>%
     filter(Fitness_diff > 0) -> egde_data_for_landscape

    ## get data for vertices
    vertices_metadata = aa_sample %>% filter(aa %in% unique(c(egde_data_for_landscape$from, egde_data_for_landscape$to))) 

    # make graph
    graph = make_graph_largest_comp(egde_data_for_landscape,vertices_metadata)

    return(graph)


}

lib_data = get_lib_data() %>% filter(aa2 %in% c("D","E"))
head(lib_data)
dim(lib_data)

# equal-abundance landscape used in the paper (graph_mean_aa_any: 800 phenotypes, 15,383 edges)
Gma=make_aa_landscape_mean_any_ignore_codon_table(
    vs_data = lib_data %>% 
                filter(aa1!="*")%>%
                filter(aa2!="*")%>%
                filter(aa3!="*")
                )
print(Gma)

saveRDS(Gma, file = sprintf("%s/graph_mean_aa_any.rds", out_path))
