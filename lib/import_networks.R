##

suppressMessages(library(igraph))

import_network = function (){
    require (igraph)
    
    path = "out_data/00.make_network/graph01.RDS"
    
    return (readRDS (path))
                    
    }
    
import_network_de = function (){
    require (igraph)
    
    path = "out_data/00.make_network/graph_nuc_de.rds"
    
    return (readRDS (path))
                    
    }
     

get_threshold = function (){
    return(-0.507774)
    
    }

get_vs_data = function(){

    path = "out_data/00.make_network/vertices_metadata.RDS"
    return (readRDS(path))
    
    }

get_es_data = function(){

    path = "out_data/00.make_network/edge_metadata.RDS"
    return (readRDS(path))
    
    }

get_vs_data_de = function(){

    path = "out_data/00.make_network/vertices_metadata_de.RDS"
    return (readRDS(path))
    
    }

get_es_data_de = function(){

    path = "out_data/00.make_network/edge_metadata_de.RDS"
    return (readRDS(path))
    
    }

get_code = function(){

    path = "out_data/00.make_network/genetic_code.rds"
    return (readRDS(path))


}

get_lib_data = function(){

    path = "out_data/00.make_network/lib_metadata.RDS"
    return (readRDS(path))


}

get_lib_data_de = function(){

    path = "out_data/00.make_network/lib_metadata_de.RDS"
    return (readRDS(path))


}

get_sv_aa = function(AA) {

   path = "out_data/00.make_network/aa_sv_list_de.rds" 

   readRDS(path)[[AA]]
}


get_subgraph_aa = function(AA) {

   path = "out_data/00.make_network/aa_graph_list_de.rds" 

   readRDS(path)[[AA]]
}


get_subgraph_stats = function() {

   path = "out_data/00.make_network/subgraph_stats_de.RDS" 

   readRDS(path)
}


# genetic_code = GENETIC_CODE %>%
#     melt(value.name="aa") %>% 
#     rownames_to_column (var = "codon") 

# saveRDS(genetic_code, "out_data/00.make_network/genetic_code.rds" )
