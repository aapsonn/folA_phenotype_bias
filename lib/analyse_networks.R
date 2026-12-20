##

is_list_of_networks <- function(obj) {
    is.list(obj) & all(unlist(lapply(obj, class)) == "igraph")
}

is_list_of_vs <- function(obj) {
    is.list(obj) & all(unlist(lapply(obj, class)) == "igraph.vs")
}


# is_list_of_networks  (all_networks)
# is_list_of_vs(cc)
# is_list_of_vs(all_networks)

##################
## edges and vertices to df
###################

vs_df <- function(vs, graph = igraph:::get_vs_graph(vs)) {
    as.data.frame(vertex_attr(graph))[as.vector(vs), ]
}

# get verticeis metadata as data frame
es_df <- function(es, graph = igraph:::get_vs_graph(es)) {
    as.data.table(edge_attr(graph))[as.vector(es), ]
}

# get verticeis metadata as data frame
vs_dt <- function(vs, graph = igraph:::get_vs_graph(vs)) {
    require(data.table)
    as.data.table(vertex_attr(graph))[as.vector(vs), ]
}

# get verticeis metadata as data frame
es_dt <- function(es, graph = igraph:::get_es_graph(es)) {
    require(data.table)
    data = as.data.table(edge_attr(graph))[as.vector(es), ]
    data$edge = as_ids(es)
    data[, c("from", "to") := tstrsplit(edge, "|", fixed=TRUE)]
    return(data)
}

# get verticeis metadata as data.table plus additional info
vs_dt2 <- function(vs, graph = igraph:::get_es_graph(vs)) {
    require(data.table)
    res <- as.data.table(vertex_attr(graph))[as.vector(vs), ]
    res$thresh <- ifelse(grepl("TMP", res$Treatment), -0.507774, -0.962697)
    res$gorder <- gorder(graph)

    res
}



lst_vs_dt <- function(lst_vs, id_name = "id", graph = NULL) {
    if (is_list_of_vs(lst_vs)) {
        if (is.null(graph)) {
            lst_vs %>% map_dfr(., vs_dt2, .id = id_name)
        } else {
            lst_vs %>% map_dfr(., vs_dt2, graph = graph, .id = id_name)
        }
    } else {
        stop("Object is not graph or list of graphs")
    }
}

##############
### get peaks
##############


get_peaks <- function(obj) {
 if (class(obj) == "igraph") {
        V(obj)[which(degree(obj, mode = "out") == 0)]
    } else {
        stop("Object is not graph or list of graphs")
    }
}



#########################
## estimate distance from a vertice to fitness peaks
#########################


vs_dist_peaks <- function(vs,
                          graph = igraph:::get_vs_graph(vs),
                          peaks = get_peaks(graph)) {
    distances(
        graph = graph,
        v = vs,
        to = peaks,
        mode = "out"
    )
}

# vs_dist_peaks (vs = V(network)[1],graph=network, peaks = peaks_all)

# function to split vectors in chuncks
chunk2 <- function(x,n) split(x, cut(seq_along(x), n, labels = FALSE))

# find peak accessibility in parallel and return matrix
vs_dist_peaks_parallel_mtx  <- function(vs,
                          graph = igraph:::get_vs_graph(vs),
                          peaks = get_peaks(graph),
                          ncores = 8)  {
    require (foreach)
    peaks_accessibility_lst <-
        foreach(
            i = iter(chunk2 (V(graph)[vs],ncores)),
            .inorder = TRUE,
            .packages = c("igraph"),
            .export=c("vs_dist_peaks","%>%")
        ) %dopar% vs_dist_peaks(vs = i, graph = graph, peaks = peaks)

    peaks_accessibility_mtx <- peaks_accessibility_lst %>% 
                              do.call("rbind",.) 
                              
    
    rownames(peaks_accessibility_mtx) <- V(graph)[vs] %>% as_ids()
                        
    return(peaks_accessibility_mtx)    

}


# find peak accessibility in parallel and return data.table
vs_dist_peaks_parallel_df  <- function(vs,
                          graph = igraph:::get_vs_graph(vs),
                          peaks = get_peaks(graph),
                          ncores = 8)  {
    require (foreach)
    peaks_accessibility_lst <-
        foreach(
            i = iter(chunk2 (V(graph)[vs],ncores)),
            .inorder = TRUE,
            .packages = c("igraph","data.table"),
            .export=c("vs_dist_peaks","%>%")
        ) %dopar% vs_dist_peaks(vs = i, graph = graph, peaks = peaks)

   peaks_accessibility_df <- peaks_accessibility_lst %>% 
                             do.call("rbind",.) %>% 
                             as.data.table
    
   peaks_accessibility_df$origin <- V(graph)[vs] %>% as_ids()
                       
   return(peaks_accessibility_df)    

}



path_to_dt <- function(path,genotype_string_len = 9) {
    char_vect <- as_ids(path)
    len <- length(char_vect)

    if (len) {
        data.table(
            origin = substr(char_vect[1], 1, genotype_string_len),
            peak = substr(char_vect[len], genotype_string_len+2, genotype_string_len+1+genotype_string_len),
            len = len
        )
    } else {
        data.table(origin = NA, name = NA, len = 0)
    }
}


path_to_dt_annotate <- function(walks_data, graph = import_network(),genotype_string_len = 9) {
    res_ends <- lapply(walks_data, path_to_dt,genotype_string_len =genotype_string_len) %>% rbindlist()
    res_ends <- res_ends[!is.na(res_ends$peak), ]

    peak_data <- res_ends$peak %>%
        unique() %>%
        V(graph)[.] %>%
        vs_dt(., graph) %>%
        # mutate(aa2_ = case_when(
        #     aa2 == "D" ~ "Asp",
        #     aa2 == "E" ~ "Glu",
        #     aa2 == "C" ~ "Cys",
        #     !aa2 %in% c("C", "D", "E") ~ "other"
        # )) %>%
        rename(
            "peak" = "name",
            "aa1.peak" = "aa1",
            "aa2.peak" = "aa2",
            "aa3.peak" = "aa3",
            "fitness.peak" = "Fitness"
        ) %>%
        mutate(aa.peak = paste(aa1.peak,aa2.peak,aa3.peak,sep="")) %>%
        select(contains("peak"))

    origin_data <- res_ends$origin %>%
        unique() %>%
        V(graph)[.] %>%
        vs_dt(., graph) %>%
        # mutate(aa2_ = case_when(
        #     aa2 == "D" ~ "Asp",
        #     aa2 == "E" ~ "Glu",
        #     aa2 == "C" ~ "Cys",
        #     !aa2 %in% c("C", "D", "E") ~ "other"
        # )) %>%
        rename(
            "origin" = "name",
            "aa1.origin" = "aa1",
            "aa2.origin" = "aa2",
            "aa3.origin" = "aa3",
            "fitness.origin" = "Fitness"
        ) %>%
        mutate(aa.origin = paste(aa1.origin,aa2.origin,aa3.origin,sep="")) %>%
        select(contains("origin"))



    data <- merge(merge(res_ends, peak_data, by = "peak"),
        origin_data,
        by = c("origin")
    )


    return(data)
}

break_cycles = function(graph) {

if( is.null(E(graph)$fix_prob_norm) ) stop("require attribute fix_prob_norm")

feedback_arc_set(graph,weights=E(graph)$fix_prob_norm) -> edges_to_remove

graph = delete_edges(graph,edges_to_remove)

graph

}

# (1-math.exp(-2*s))/(1-math.exp(-2*N*s))
kimura.fp = function (s,N){
    (1-exp(-2*s))/(1-exp(-2*N*s)) 
} 

prepare_graph_for_simulation = function(graph,N,keep_peaks = T){

    graph_reversed = reverse_edges(graph)
    graph_combined = graph + graph_reversed

    Fitness_diff_1 = E(graph_combined)$Fitness_diff_1
    Fitness_diff_2 = E(graph_combined)$Fitness_diff_2

    # remove NA values
    Fitness_diff_1[is.na(Fitness_diff_1)] = 0
    Fitness_diff_2[is.na(Fitness_diff_2)] = 0

    # combine fitnesses differences
    E(graph_combined)$Fitness_diff = 
        Fitness_diff_1 - Fitness_diff_2

    E(graph_combined)$kimura_fp = kimura.fp(E(graph_combined)$Fitness_diff,N)

    # remove edges with 0 kimura_fp
    graph_combined = graph_combined - E(graph_combined)[E(graph_combined)$kimura_fp==0]

    # add weights of outgoing edges
    sum_weigts = 
    strength( graph_combined, mode = "out", weights = E(graph_combined)$kimura_fp) %>%
        {data.table(tail = names(.),sum_weigts = .)} 

    # normalize kimura_fp   
    res_norm = data.table(
        tail = tail_of(graph_combined,E(graph_combined)) %>% as_ids,
        kimura_fp  = E(graph_combined)$kimura_fp ) %>%
        left_join(sum_weigts, by= "tail") %>% 
        mutate(fix_prob_norm = kimura_fp/sum_weigts) 
    
    if (!all.equal(
        { tail_of(graph_combined, E(graph_combined)) %>% as_ids },
            res_norm$tail)) {stop("wrong order vertices")}


    E(graph_combined)$fix_prob_norm = res_norm$fix_prob_norm

    # remove outgoing edges from peaks

    if (keep_peaks){
        peaks = graph %>% get_peaks %>% as_ids
        graph_combined = 
            graph_combined - E(graph_combined)[from(peaks)]
    }

    return(graph_combined)
}

