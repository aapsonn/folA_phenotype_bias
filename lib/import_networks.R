##

suppressMessages(library(igraph))

import_network = function (){
    require (igraph)
    
    path = "out_data/landscape/graph01.RDS"
    
    return (readRDS (path))
                    
    }
    
import_network_de = function (){
    require (igraph)
    
    path = "out_data/landscape/graph_nuc.rds"
    
    return (readRDS (path))
                    
    }
     

get_threshold = function (){
    return(-0.507774)
    
    }

get_vs_data_de = function(){

    path = "out_data/landscape/vertices_metadata_de.RDS"
    return (readRDS(path))
    
    }

get_es_data_de = function(){

    path = "out_data/landscape/edge_metadata_de.RDS"
    return (readRDS(path))
    
    }

get_code = function(){

    path = "out_data/landscape/genetic_code.rds"
    return (readRDS(path))


}

get_lib_data = function(){

    path = "out_data/landscape/lib_metadata.RDS"
    return (readRDS(path))


}

get_lib_data_de = function(){

    path = "out_data/landscape/lib_metadata_de.RDS"
    return (readRDS(path))


}

# genetic_code = GENETIC_CODE %>%
#     melt(value.name="aa") %>% 
#     rownames_to_column (var = "codon") 

# saveRDS(genetic_code, "out_data/landscape/genetic_code.rds" )
