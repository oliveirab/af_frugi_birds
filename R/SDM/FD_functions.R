# Function for calculating FD from a list of species
# sps = list of species
# traitdata = trait data
# minsp = mininum N species for calculationg FD
# bd = bandwidth
FD_from_list <- function(sps, traitdata, bd, minsp=3, get_volume = T, samples.per.point = 100){
  # build tree with species
  if(length(sps) < minsp){  NA  }
  else{
    td <- traitdata[which(rownames(traitdata) %in% sps),]
    # calculate FD
    FD_tmp <- hypervolume_gaussian(data=td, 
                                   samples.per.point = samples.per.point,
                                   kde.bandwidth = bd,
                                   verbose = F)
    if(get_volume == T){
      return(get_volume(FD_tmp))
    }
    if(get_volume == F){
      return(FD_tmp)
    }
  }
}

# calculates FD from a randon selection of n species from the given list of species
# pool = species pool from which to sample
# n = n species to sample
# traitdata = trait data
# bd = bandwidth
# internal function for FD_from_random
FD_random <- function(pool, n, traitdata, bd, get_volume = T, samples.per.point = 100){
  # random sample n species from the pool
  sp.tmp <- pool[sample(1:length(pool), n, replace = F)]
  # build traitdata with this random species
  traitdata_tmp <- traitdata[which(rownames(traitdata) %in% sp.tmp),]
  # calculate FD
  FD_tmp <- hypervolume_gaussian(data=traitdata_tmp, 
                                 samples.per.point = samples.per.point,
                                 kde.bandwidth = bd,
                                 verbose = F)
  
  if(get_volume == T){
    return(get_volume(FD_tmp))
  }
  if(get_volume == F){
    return(FD_tmp)
  }
}
FD_from_random <- function(pool, n, traitdata, bd, runs=100, 
                           get_volume = T, samples.per.point = 100, .parallel = F){
  if(runs<1){cat("ERROR: 'run' has to be higher than 1") ; stop()}
  if(n < 3) { return(rep(NA, runs)) } # do not calculate FD for less than 3 species
  else{
    if (length(pool) == 0) { return(rep(NA, runs)) }
    else{
      if(!.parallel){
        replicate(runs, FD_random(pool, 
                                  n, 
                                  traitdata, 
                                  bd, 
                                  get_volume = get_volume, 
                                  samples.per.point = samples.per.point))
      }
      else{
        ncores <- detectCores()
        cl <- makeCluster(ncores)
        
        clusterExport(cl, c("pool","n","bd","get_volume", 
                            "samples.per.point", "FD_random"), envir = .GlobalEnv)
        
        pbreplicate(runs, FD_random(pool, 
                                    n, 
                                    traitdata, 
                                    bd, 
                                    get_volume = get_volume, 
                                    samples.per.point = samples.per.point),
                    cl = cl)
        stopCluster(cl)
      }
    }
  }
}


# calculates hypervolume overlap statistics from two given hypervolumes
hyper_stats <- function(hvol1, hvol2){
  if(is.null(hvol1) | is.null(hvol2) | is.na(hvol1) | is.na(hvol2)){
    return(NA)
  }
  else{
    get_volume(hypervolume_set(hvol1, hvol2, 
                               check.memory = FALSE, 
                               verbose = FALSE)[[3]]) # get the intersect area
    
  }
}
