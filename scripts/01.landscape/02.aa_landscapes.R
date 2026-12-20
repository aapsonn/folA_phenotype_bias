# Author: Andrei Papkou (aapsonn@gmail.com)
# Step 2. Genotype landscape and the two amino-acid ("equal-abundance") landscapes.
# Code from 03.compare_aa_langscape_de/01.dna_vs_aa_landscape.ipynb (cells 7, 13, 14, 15, 18, 19, 32, 34, 36).
# Writes out_data/03.compare_aa_langscape_de/graph_nuc.rds, graph_mean_aa.rds, graph_mean_aa_any.rds
# Run from the repository root:  Rscript scripts/01.landscape/02.aa_landscapes.R

options(warn = -1)
suppressMessages({
    library(Biostrings)
    library(tidyverse)
    library(data.table)
    library(igraph)
    library(reshape2)
})
suppressMessages({
    source("lib/save_read_fast.R")
    source("lib/import_networks.R")
    source("lib/analyse_networks.R")
})
out_path <- "out_data/03.compare_aa_langscape_de"
dir.create(out_path, showWarnings = FALSE, recursive = TRUE)


# amino acid changes possible by one nucleotide substitution (codon table)
get_code() %>%  pull(codon) -> codons
stringdist::stringdistmatrix(codons,method="hamming",useNames="strings") -> dist_mat

dist_mat %>% as.matrix %>% melt %>% 
    rename(codon1=1, codon2=2, dist=3) %>% filter(dist==1) %>%
    left_join(get_code() %>% rename(aa1=aa), by=c("codon1"="codon")) %>%
    left_join(get_code() %>% rename(aa2=aa), by=c("codon2"="codon")) %>% 
    filter(aa1!=aa2 & aa1!="*" & aa2!="*") %>%
    group_by(codon1,aa1) %>% 
    summarise(codon2 = paste(codon2, collapse=","),
              aa2_list = paste(aa2, collapse=","),
              uniqu_aa2 = length(unique(aa2)),
              n = n()) -> dist_df

dist_mat %>% as.matrix %>% melt %>% 
    rename(codon1=1, codon2=2, dist=3) %>% filter(dist==1) %>%
    left_join(get_code() %>% rename(aa1=aa), by=c("codon1"="codon")) %>%
    left_join(get_code() %>% rename(aa2=aa), by=c("codon2"="codon")) %>% 
    filter(aa1!=aa2 & aa1!="*" & aa2!="*") %>% 
    mutate (legitimate = paste(aa1,aa2, sep=">")) %>% 
    pull(legitimate) %>% unique -> legitimate_steps

legitimate_steps %>% length
legitimate_steps %>% head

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


make_aa_landscape_mean <- function(vs_data, legitimate_steps){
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
     filter(Fitness_diff > 0) %>% ## filter strictly increasing steps
 
     mutate( pos1 = paste(aa1_from,aa1_to,sep=">") %in% legitimate_steps,
            pos2 = paste(aa2_from,aa2_to,sep=">") %in% legitimate_steps,
            pos3 = paste(aa3_from,aa3_to,sep=">") %in% legitimate_steps) %>% ## find legitimate steps at  pos 1,2,3
    filter(pos1 | pos2 | pos3) %>%   ## filter only legitimate steps
    select(!c(pos1,pos2,pos3))-> egde_data_for_landscape

    ## get data for vertices
    vertices_metadata = aa_sample %>% filter(aa %in% unique(c(egde_data_for_landscape$from, egde_data_for_landscape$to))) 

    # make graph
    graph = make_graph_largest_comp(egde_data_for_landscape,vertices_metadata)

    return(graph)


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

# equal-abundance landscape respecting the codon table (graph_mean_aa: 800 phenotypes, 6,317 edges)
## approx 14 sec
Gmn = make_aa_landscape_mean (vs_data = lib_data, legitimate_steps=legitimate_steps)
print(Gmn)

saveRDS(Gmn, file = sprintf("%s/graph_mean_aa.rds", out_path))

# equal-abundance landscape used in the paper (graph_mean_aa_any: 800 phenotypes, 15,383 edges)
Gma=make_aa_landscape_mean_any_ignore_codon_table(
    vs_data = lib_data %>% 
                filter(aa1!="*")%>%
                filter(aa2!="*")%>%
                filter(aa3!="*")
                )
print(Gma)

saveRDS(Gma, file = sprintf("%s/graph_mean_aa_any.rds", out_path))

# genotype landscape (14,853 genotypes, 146,960 edges)
Gn_full = import_network()
vert = V(Gn_full)[V(Gn_full)$aa1 !="*" & V(Gn_full)$aa3 !="*" & V(Gn_full)$aa2 %in% c("D","E")] 
Gn = induced_subgraph(Gn_full, vert)
print(Gn)
V(Gn)$aa %>% unique %>% length

saveRDS(Gn, file = sprintf("%s/graph_nuc.rds", out_path))
