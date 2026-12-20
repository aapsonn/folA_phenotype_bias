

##fast reading and saving compressed files from http://stackoverflow.com/questions/28927750/what-is-the-method-to-save-objects-in-a-compressed-form-using-multiple-threads-c

readRDS.gz <- function(file_path,threads=4) {
    require(doParallel)
    con <- pipe(sprintf("pigz -d -c -p%d %s",threads,file_path))
    object <- readRDS(file = con)
    close(con)
    return(object)
}

saveRDS.gz <- function(object,file_path,threads=4) {
    require(doParallel)
    con <- pipe(sprintf("pigz -p%s > %s",threads,file_path))
    saveRDS(object, file = con)
    close(con)
}


##read.gz<-function(file_path="",threads=8){
##    require(doParallel)
##    con <- pipe(sprintf("pigz -d -c -p%s %s",threads,file_path))
##    read(file = file_path); close(con)
##}

