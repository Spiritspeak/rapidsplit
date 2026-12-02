
# TODO:
# Add signal-detection theory example
# Add multisession example
# Update vignette
# Add variance-deviation plot
# Write detailed test script

#' rapidsplit
#' @description A fast algorithm for computing stratified permutation-based split-half reliability.
#'
#' @param data Dataset, a \code{data.frame}.
#' @param subjvar Subject ID variable name, a \code{character}.
#' @param aggvar Name of variable whose values to aggregate, a \code{character}.
#' Examples include reaction times and error rates.
#' @param diffvars Names of variables that determine which conditions 
#' need to be subtracted from each other, a \code{character}.
#' @param stratvars Additional variables that the splits should 
#' be stratified by; a \code{character}.
#' @param subscorevar A name identifying subgroups within 
#' a participant's data from which separate scores should be computed, after which 
#' these would be averaged together to compute a participant's final score. 
#' A typical use case is the D-score of the implicit association task,
#' as well as when computing the reliability of averaging together multiple 
#' measurement occasions, like in ICC1k. A \code{character}.
#' @param sessionvar If this argument is given, within-participant repeated-measures reliability
#' will be computed, instead of the usual between-person split-half reliability. 
#' The result identifies to what extent differences among a participant's scores represent
#' true differences versus statistical noise. 
#' This argument should be a name identifying subgroups within a participant's data
#' which represent different measurement sessions; a \code{character}.
#' If given, all participants in the data must have at least 2 sessions.
#' @param splits Number of split-halves to average, an \code{integer}. 
#' It is recommended to use around 5000.
#' @param aggfunc The function by which to aggregate the variable 
#' defined in \code{aggvar}; can be \code{"means"}, \code{"medians"}, 
#' or a custom function (not a function name). 
#' This custom function must take a numeric vector and output a single value.
#' @param errorhandling A list with 4 named items, to be used to replace error trials
#'  with the block mean of correct responses plus a fixed penalty, as in the IAT D-score.
#'  The 4 items are \code{type} which can be set to \code{"none"} for no error replacement, 
#'  or \code{"fixedpenalty"} to replace error trials as described;
#'  \code{errorvar} requires name of the \code{logical} variable indicating an incorrect response
#'  (as \code{TRUE}); \code{fixedpenalty} indicates how much of a penalty should be added 
#'  to said block mean; and \code{blockvar} indicates the name of the block variable.
#' @param standardize Whether to divide by scores by the subject's SD; a \code{logical}. 
#' Regardless of whether error penalization is utilized, this standardization 
#' will be based on the unpenalized SD of correct and incorrect trials, as in the IAT D-score.
#' @param include.scores Include all individual split-half scores?
#' @param verbose Display progress bars? Defaults to \code{TRUE}.
#' @param check Check input for possible problems?
#'
#' @return A \code{list} containing 
#' 
#' * \code{r}: the averaged reliability.
#' 
#' * \code{ci}: the 95% confidence intervals.
#' 
#' * \code{allcors}: a vector with the reliability of each iteration.
#' 
#' * \code{nobs}: a vector with (1) the number of participants,
#' (2) the average number of values per session per participant, and
#' (3) the degrees of freedom of the correlation coefficient
#' 
#'   * N participants - 2 for the regular split-half reliability
#'   
#'   * N sessions - N participants - 1 for repeated-measures reliability 
#'   (if \code{sessionvar} was given)
#' 
#' * \code{rcomponents}: a list containing the mean variance of the scores of both halves, 
#' as well as their mean covariance.
#' 
#' * \code{scores}: the individual participants scores in each split-half, 
#' contained in a list with two matrices (Only included if requested with \code{include.scores}).
#' 
#' @md
#' 
#' @note
#' * [rapidsplit()] function can use a lot of memory in one go. 
#' If you are computing the reliability of a large dataset or you have little RAM, 
#' it may pay off to use [rapidsplit.chunks()] instead.
#' 
#' * It is currently unclear it is better to pre-process your data before or after splitting it. 
#' If you are computing the IAT D-score, 
#' you can therefore use \code{errorhandling} and \code{standardize} to perform these two actions
#' after splitting, or you can process your data before splitting and forgo these two options.
#' 
#' @details
#' [rapidsplit()] computes split-half reliability using the following sequence of operations
#' (with optional steps between brackets): 
#' * Splitting
#' * (Replacing error trials within block within split)
#' * Computing aggregates per condition (per subscore and session) per person
#' * Subtracting conditions from each other
#' * (Dividing the resulting (sub)score by the SD of the data used to compute that (sub)score)
#' * (Averaging subscores together into a single score per person)
#' * (Subtracting a participant's mean from their scores in each session,
#' if a \code{sessionvar} was given)
#' * Computing the covariances of scores from one half with scores from the other half 
#' for every split
#' * Computing the variances of scores within each half for every split
#' * Computing the average split-half correlation with the average variances and covariance 
#' across all splits, using [corStatsByColumns()]
#' * Applying the Spearman-Brown formula to the absolute correlation 
#' using [spearmanBrown()], and restoring the original sign after
#' 
#' [cormean()] was used to aggregate correlations in previous versions 
#' of this package & in the associated manuscript, but the method based on 
#' (co)variance averaging was found to be more accurate. This was suggested by 
#' prof. John Christie of Dalhousie University.
#' 
#' @references Kahveci, S., Bathke, A.C. & Blechert, J. (2024) 
#' Reaction-time task reliability is more accurately computed with 
#' permutation-based split-half correlations than with Cronbach’s alpha. 
#' Psychonomic Bulletin and Review. \doi{10.3758/s13423-024-02597-y}
#' 
#' @export
#' @author Sercan Kahveci
#' @examples 
#' 
#' data(foodAAT)
#' # Reliability of the double difference score:
#' # {RT(push food)-RT(pull food)} - {RT(push object)-RT(pull object)}
#' 
#' frel<-rapidsplit(data=foodAAT,
#'                  subjvar="subjectid",
#'                  diffvars=c("is_pull","is_target"),
#'                  stratvars="stimid",
#'                  aggvar="RT",
#'                  splits=100)
#' print(frel)
#' plot(frel,type="average")
#' 
#'            
#' # Compute a single random split-half reliability of the error rate
#' rapidsplit(data=foodAAT,
#'            subjvar="subjectid",
#'            aggvar="error",
#'            splits=1,
#'            aggfunc="means")
#' 
#' 
#' # Compute the reliability of an IAT D-score
#' data(raceIAT)
#' rapidsplit(data=raceIAT,
#'            subjvar="session_id",
#'            diffvars="congruent",
#'            subscorevar="blocktype",
#'            aggvar="latency",
#'            errorhandling=list(type="fixedpenalty",errorvar="error",
#'                               fixedpenalty=600,blockvar="block_number"),
#'            splits=10,
#'            standardize=TRUE)
#' 
rapidsplit<-function(data,subjvar,aggvar,diffvars=NULL,
                     stratvars=NULL,subscorevar=NULL,sessionvar=NULL,
                     splits=6000L,
                     aggfunc=c("means","medians"),
                     errorhandling=list(type=c("none","fixedpenalty"),
                                        errorvar=NULL,fixedpenalty=600,blockvar=NULL),
                     standardize=FALSE,include.scores=TRUE,verbose=TRUE,check=TRUE){
  data<-as.data.frame(data)
  
  # process errorhandling object
  errorhandling<-checkerrorhandling(errorhandling)
  
  # check input
  if(check){
    datachecker(data=data,subjvar=subjvar,aggvar=aggvar,diffvars=diffvars,
                stratvars=stratvars,subscorevar=subscorevar,sessionvar=sessionvar,
                errorhandling=errorhandling,standardize=standardize)
  }
  
  # Arrange properly
  runorder<-do.call(order,data[c(subjvar,subscorevar,sessionvar,
                                 errorhandling$blockvar,diffvars,stratvars)])
  arr.ds<- data[runorder,c(subjvar,subscorevar,sessionvar,
                           errorhandling$blockvar,diffvars,stratvars,
                           aggvar,errorhandling$errorvar)]
  rm(data)
  
  # Convert all index variables to consecutive integers
  origpps<-funique(arr.ds[[subjvar]])
  arr.ds[[".origsubjvar"]] <- arr.ds[[subjvar]]
  if(!is.null(sessionvar)){  arr.ds[[".origsessionvar"]] <- arr.ds[[sessionvar]] }
  arr.ds[c(subjvar,subscorevar,sessionvar,diffvars,stratvars)]<-
    cols2ids(arr.ds[c(subjvar,subscorevar,sessionvar,diffvars,stratvars)])
  
  # Create indices
  arr.ds[[".diffidx"]]<-do.call(paste,arr.ds[,c(subjvar,sessionvar,subscorevar,diffvars),drop=FALSE])
  arr.ds[[".subscore"]]<-do.call(paste,arr.ds[,c(subjvar,sessionvar,subscorevar),drop=FALSE])
  arr.ds[[".session"]]<-do.call(paste,arr.ds[,c(subjvar,sessionvar),drop=FALSE])
  subscores<-funique(arr.ds[[".subscore"]])
  sessions<-funique(arr.ds[[".session"]])
  pps<-funique(arr.ds[[subjvar]])
  
  diffidx<-funique(arr.ds[,c(subjvar,sessionvar,subscorevar,diffvars,".subscore",".diffidx"),drop=FALSE])
  subscorelist<-split(arr.ds,arr.ds[[".subscore"]])[subscores]
  difflist<-split(arr.ds,arr.ds[[".diffidx"]])[funique(diffidx[[".diffidx"]])]
  
  # Compute splithalf masks by subscore
  keys<-setNames(vector(mode="list",length=length(subscores)),subscores)
  if(verbose){
    cat("Generating splits...\n")
    pb <- txtProgressBar(min = 0L, max = length(subscores), initial = 0L)
  }
  for(ss in subscores){
    if(verbose){ setTxtProgressBar(pb,which(ss==subscores)) }
    iterds<-subscorelist[[ss]][,c(diffvars,stratvars),drop=FALSE]
    grsizes<-runlengths(do.call(paste,args=iterds))
    if(length(grsizes)==0L){grsizes<-nrow(iterds)}
    keys[[ss]]<-stratifiedItersplits(splits=splits, groupsizes=grsizes)
  }
  antikeys<-lapply(keys,function(x) !x)
  if(verbose){close(pb)}
  
  # Generate aggvar matrix and apply error rule
  if(errorhandling$type!="none"){
    aggdim<-"matrix"
    arr.ds[[".blockidx"]]<-
      do.call(paste,arr.ds[,c(subjvar,sessionvar,subscorevar,errorhandling$blockvar),drop=FALSE])
    blockidx<-funique(arr.ds[[".blockidx"]])
    aggmats<-split(x=arr.ds[[aggvar]],f=arr.ds[[".blockidx"]])[blockidx] |> 
      lapply(function(x){ matrix(x,nrow=length(x),ncol=splits)})
    
    # Apply error rule
    if(verbose){
      cat("Replacing error trials\n")
      pb <- txtProgressBar(min = 0L, max = length(blockidx), initial = 0L)
    }
    for(i in seq_along(blockidx)){
      if(verbose){ setTxtProgressBar(pb,i) }
      
      # get mask
      ss<-arr.ds[[".subscore"]][arr.ds[[".blockidx"]]==blockidx[i]][1L]
      maskkey<-arr.ds[arr.ds[[".subscore"]]==ss,".blockidx"]==blockidx[i]
      errorvec<-as.logical(arr.ds[[errorhandling$errorvar]][arr.ds[[".blockidx"]]==blockidx[i]])
      
      # replace errors in key
      aggmats[[blockidx[i]]] <- 
        ReplaceErrorsFixed(x=aggmats[[blockidx[i]]],
                           mask=keys[[ss]][maskkey,],
                           error=errorvec,
                           penalty=errorhandling[["fixedpenalty"]])
      
      # replace errors in antikey
      aggmats[[blockidx[i]]] <- 
        ReplaceErrorsFixed(x=aggmats[[blockidx[i]]],
                           mask=antikeys[[ss]][maskkey,],
                           error=errorvec,
                           penalty=errorhandling[["fixedpenalty"]])
    }
    # Merge to align with arr.ds
    aggmat<-do.call(rbind,aggmats)
    rm(aggmats)
    if(verbose){close(pb)}
    
  }else if(errorhandling$type=="none"){
    aggdim<-"vector"
  }
  
  # Select aggregator type
  if(all(is.function(aggfunc))){
    custom.aggfunc<-aggfunc
    aggfunc<-"custom"
  }else{
    aggfunc<-match.arg(aggfunc)
  }
  if(aggdim=="vector"){
    if(aggfunc=="means"){
      aggfunc<-meansByMask
    }else if(aggfunc=="medians"){
      aggfunc<-mediansByMask
    }else if(aggfunc=="custom"){
      aggfunc<-makeCustomAggregator(custom.aggfunc)
    }
  }else if(aggdim=="matrix"){
    if(aggfunc=="means"){
      aggfunc<-colMeansMasked
    }else if(aggfunc=="medians"){
      aggfunc<-colMediansMasked
    }else if(aggfunc=="custom"){
      aggfunc<-makeCustomAggregator2(custom.aggfunc)
    }
  }
  
  # Get aggregates per condition
  keymeans<-antikeymeans<-matrix(ncol=splits,nrow=length(difflist))
  if(verbose){
    cat("Aggregating conditions...\n")
    pb <- txtProgressBar(min = 0L, max = length(difflist), initial = 0L) 
  }
  rownames(keymeans)<-rownames(antikeymeans)<-names(difflist)
  for(i in seq_along(difflist)){
    if(verbose){ setTxtProgressBar(pb,i) }
    ssid<-difflist[[i]][[".subscore"]][1L]
    diffid<-names(difflist)[i]
    
    if(aggdim=="vector"){
      keymeans[i,]<-
        aggfunc(x=difflist[[i]][[aggvar]],
                mask=keys[[ssid]][subscorelist[[ssid]][[".diffidx"]]==diffid,,drop=FALSE])
      antikeymeans[i,]<-
        aggfunc(x=difflist[[i]][[aggvar]],
                mask=antikeys[[ssid]][subscorelist[[ssid]][[".diffidx"]]==diffid,,drop=FALSE])
      
    }else{
      diffkey<-arr.ds[[".diffidx"]]==diffid
      keymeans[i,]<-
        aggfunc(x=aggmat[diffkey,],
                mask=keys[[ssid]][subscorelist[[ssid]][[".diffidx"]]==diffid,,drop=FALSE])
      antikeymeans[i,]<-
        aggfunc(x=aggmat[diffkey,],
                mask=antikeys[[ssid]][subscorelist[[ssid]][[".diffidx"]]==diffid,,drop=FALSE])
    }
  }
  if(aggdim=="matrix"){ rm(aggmat) }
  if(verbose){close(pb)}
  
  # Get scores
  if(length(diffvars)>0L){
    diffidx[[".valence"]]<-Reduce(`*`,x=clamp.range(diffidx[diffvars]))
    keyscores<-antikeyscores<-matrix(ncol=splits,nrow=length(subscores),
                                     dimnames=list(subscores,NULL))
    for(i in seq_along(subscores)){
      keyscores[i,]<-
        colSums(keymeans[diffidx[[".subscore"]]==subscores[i],,drop=FALSE] * 
                  diffidx[[".valence"]][diffidx[[".subscore"]]==subscores[i]])
      
      antikeyscores[i,]<-
        colSums(antikeymeans[diffidx[[".subscore"]]==subscores[i],,drop=FALSE] * 
                  diffidx[[".valence"]][diffidx[[".subscore"]]==subscores[i]])
    }
  }else{
    keyscores<-keymeans
    antikeyscores<-antikeymeans
  }
  
  # Standardize if necessary
  if(standardize){
    keysds<-antikeysds<-matrix(ncol=splits,nrow=length(subscorelist),
                               dimnames=list(subscores,NULL))
    if(verbose){
      cat("Computing standard deviations to standardize scores by...\n")
      pb <- txtProgressBar(min = 0L, max = length(subscorelist), initial = 0L) 
    }
    for(ss in names(subscorelist)){
      if(verbose){ setTxtProgressBar(pb,which(ss==subscores)) }
      keysds[ss,] <- sdsByMask(x=subscorelist[[ss]][[aggvar]], mask=keys[[ss]])
      antikeysds[ss,] <- sdsByMask(x=subscorelist[[ss]][[aggvar]], mask=antikeys[[ss]])
    }
    keyscores<-keyscores/keysds
    antikeyscores<-antikeyscores/antikeysds
    if(verbose){ close(pb) }
  }
  
  # Aggregate into single scores, if there were subscores
  if(length(subscorevar)>0L){
    newkeyscores<-newantikeyscores<-matrix(ncol=splits,nrow=length(sessions),
                                           dimnames=list(sessions,NULL))
    for(i in seq_along(sessions)){
      ss<-funique(arr.ds[[".subscore"]][arr.ds[[".session"]]==sessions[i]])
      newkeyscores[i,]<-colMeans(keyscores[ss,,drop=FALSE])
      newantikeyscores[i,]<-colMeans(antikeyscores[ss,,drop=FALSE])
    }
    keyscores<-newkeyscores
    antikeyscores<-newantikeyscores
  }
  
  # Subtract session mean out, if there were multiple sessions
  if(length(sessionvar)>0L){
    keyscores[] <- 
      removePersonMeans(x = keyscores, 
                        ppvec = arr.ds[fmatch(rownames(keyscores),arr.ds[[".session"]]),
                                       subjvar,drop=T])
    antikeyscores[] <- 
      removePersonMeans(x = antikeyscores, 
                        ppvec = arr.ds[fmatch(rownames(antikeyscores),arr.ds[[".session"]]),
                                       subjvar,drop=T])
  }
  
  # Rename matrix rows to fit names in dataset
  arr.ds[[".origsession"]] <- paste(arr.ds[[".origsubjvar"]],arr.ds[[".origsessionvar"]])
  rownames(keyscores)<-
    arr.ds[fmatch(rownames(keyscores),arr.ds[[".session"]]),".origsession",drop=T]
  rownames(antikeyscores)<-
    arr.ds[fmatch(rownames(antikeyscores),arr.ds[[".session"]]),".origsession",drop=T]
  
  # Get correlations
  coraggs<-corStatsByColumns(keyscores,antikeyscores)
  
  # Get other stats
  sampsize <- length(pps)
  testsize <- mean(sapply(sessions,\(x) sum(arr.ds[[".session"]]==x)))
  df <- nrow(keyscores) - 1 - if(length(sessionvar)>0){ length(pps) }else{ 1 }
  # (Repeated-measures correlation loses DF for each mean computed from the data)
  if(length(sessionvar)>0){
    cortype <- "Repeated-Measures"
  }else{
    cortype <- "Between-Subjects"
  }
  
  # Form output
  out<-list(r=spearmanBrown(coraggs$cormean),
            ci=quantile(spearmanBrown(coraggs$allcors),c(.025,.975)),
            allcors=spearmanBrown(coraggs$allcors),
            nobs=c(sampsize=sampsize,testsize=testsize,df=df),
            type=cortype,
            rcomponents=list(half1var=coraggs$meanxvar,
                             half2var=coraggs$meanyvar,
                             covar=coraggs$meancovar))
  
  # Add individual split halves if requested
  if(include.scores){
    keycols <- c(".origsubjvar",
                 if(any(colnames(arr.ds)==".origsessionvar")){".origsessionvar"}else{NULL})
    keyset <- arr.ds[fmatch(rownames(keyscores),arr.ds[[".origsession"]]),
                     keycols,drop=F]
    colnames(keyset) <- c(subjvar,sessionvar)
    out$scores <- list(half1=keyscores,
                       half2=antikeyscores,
                       key=keyset)
  }
  
  # Add class
  out <- structure(out,class="rapidsplit")
  
  # return
  return(out)
}

#' @param x \code{rapidsplit} object to print or plot.
#' @param goal_r A goal reliability value, which will be used to compute the required test size.
#' @param ... Ignored.
#' @export
#' @rdname rapidsplit
print.rapidsplit<-function(x,goal_r=.80,...){
  coefstr<-paste0("Full-length ",tolower(x$type)," split-half reliability (Spearman-Brown coefficient):\n",
                  "rSB (",mf(x$nobs["df"]),") = ",mf(x$r),
                  ", 95%CI [", mf(x$ci[1]), ", ", mf(x$ci[2]),"]",
                  ", p = ",mf(r2p(x$r,x$nobs["df"]),digits=3L),
                  ", based on ",length(x$allcors)," permutations","\n",
                  "Computed from ",mf(x$nobs["sampsize"])," participants",
                  " and an average test size of ",mf(x$nobs["testsize"])," trials/items.\n")
  rss<-requiredTestSize(obs_r=c(x$r,x$ci),n=x$nobs[2],goal_r=goal_r)
  sizestr<-paste0("To achieve r = ",mf(goal_r),", the required test size is ",
                  mf(rss[1],0),
                  ", 95%CI [",mf(rss[3],0),", ",mf(rss[2],0),"]")
  cat(coefstr,sizestr,sep="")
}

#' @param type Character argument indicating what should be plotted. 
#' By default, this plots the random split whose correlation is closest to the average.
#' However, this can also plot the random split with 
#' the \code{"minimum"} or \code{"maximum"} split-half correlation, or any \code{"random"} split. 
#' \code{"all"} splits can also be plotted together in one figure, while
#' \code{"many"} implies up to 10,000 points will be drawn.
#' @param show.labels Should participant IDs be shown above their points in the scatterplot?
#' Defaults to \code{TRUE} and is ignored when \code{type} is \code{"all"} or \code{"many"}.
#' If multiple sessions exist per participant, they are mentioned after 
#' a slash following the participant ID.
#'
#' @export
#' @rdname rapidsplit
plot.rapidsplit<-function(x,type=c("average","minimum","maximum","random","all","many"),
                          show.labels=TRUE,...){
  if(!any(names(x)=="scores")){
    message("Individual split-half scores were not included in rapidsplit object, so cannot be plotted")
    return()
  }
  type<-match.arg(type)
  if(type=="average"){
    title<-"Split-half Scatterplot for\nIteration with Average Reliability"
    idx<-which.min(abs(x$allcors-x$r))
  }else if(type=="minimum"){
    title<-"Split-half Scatterplot for\nIteration with the Lowest Reliability"
    idx<-which.min(x$allcors)
  }else if(type=="maximum"){
    title<-"Split-half Scatterplot for\nIteration with the Highest Reliability"
    idx<-which.max(x$allcors)
  }else if(type=="random"){
    title<-"Split-half Scatterplot for Random Iteration"
    idx<-sample(seq_along(x$allcors),1L)
  }else if(type=="all"){
    title<-"Split-half Scatterplot for All Iterations"
    idx<-seq_along(x$allcors)
  }else if(type=="many"){
    niters<-min(length(x$allcors),floor(10000/nrow(x$scores$half1)))
    title<-paste0("Split-half Scatterplot for ",niters," Iterations")
    idx<-sample(seq_along(x$allcors),niters)
  }
  title <- paste0(title,"\n(r = ", mf(ifelse(length(idx)==1L,x$allcors[idx],x$r)),")")
  
  h1vals<-x$scores$half1[,idx] |> as.vector()
  h2vals<-x$scores$half2[,idx] |> as.vector()
  plot(h1vals,h2vals,pch=16,cex=.5,main=title,
       xlab="Half 1 computed score",ylab="Half 2 computed score",
       col=rgb(0,0,0,ifelse(length(idx)==1L,1,1/sqrt(length(idx)))))
  if(length(idx)==1L && show.labels){
    pointnames <- x$scores$key[,1,drop=T]
    if(ncol(x$scores$key)>1){
      pointnames <- paste0(pointnames,"/",x$scores$key[,2,drop=T])
    }
    text(h1vals,h2vals,pointnames,cex= 0.7, pos=3, offset=0.3)
  }
}



#' @rdname rapidsplit
#'
#' @param split.chunksize,sample.chunksize Number of chunks to divide the splits and sample in 
#' for more memory-efficient computation. This has no bearing on the result.
#'
#' @export
#'
#' @examples
#' 
#' # Compute the reliability of mean RT
#' # in subsets of 200 splits and 100 participants per run
#' rapidsplit.chunks(data=foodAAT,
#'                   subjvar="subjectid",
#'                   aggvar="RT",
#'                   splits=400,
#'                   split.chunksize=200,
#'                   sample.chunksize=50)
#' 
rapidsplit.chunks <-
  function(data,subjvar,aggvar,diffvars=NULL,stratvars=NULL,
           subscorevar=NULL,sessionvar=NULL,
           splits=6000L,
           aggfunc=c("means","medians"),
           errorhandling=list(type=c("none","fixedpenalty"),
                              errorvar=NULL,fixedpenalty=600,blockvar=NULL),
           standardize=FALSE,include.scores=TRUE,verbose=TRUE,check=TRUE,
           split.chunksize=2000L,sample.chunksize=100L){
  
  # process errorhandling object
  errorhandling <- checkerrorhandling(errorhandling)
  
  # check input
  if(check){
    datachecker(data=data,subjvar=subjvar,aggvar=aggvar,diffvars=diffvars,
                stratvars=stratvars,subscorevar=subscorevar,sessionvar=sessionvar,
                errorhandling=errorhandling,standardize=standardize)
  }
  
  # check extra args
  stopifnot(is.numeric(sample.chunksize), sample.chunksize > 1)
  stopifnot(is.numeric(split.chunksize), split.chunksize > 0)
  
  # Get split counts
  split.chunks <- c(rep(split.chunksize,times=floor(splits/split.chunksize)),
                    splits %% split.chunksize)
  allpps <- funique(data[[subjvar]])
  sample.chunksizes <- c(rep(sample.chunksize,times=floor(length(allpps)/sample.chunksize)),
                         length(allpps) %% sample.chunksize)
  if(sample.chunksizes[length(sample.chunksizes)]==1){
    sample.chunksizes[length(sample.chunksizes)-1] <- sample.chunksizes[length(sample.chunksizes)-1] + 1
    sample.chunksizes <- sample.chunksizes[seq_len(length(sample.chunksizes)-1L)]
  }
  sample.chunks <- split(allpps,rep(seq_along(sample.chunksizes),times=sample.chunksizes))
  
  # Run split chunks one by one
  outcomes<-list()
  if(verbose){ 
    cat("Running rapidsplit() in chunks...\n")
    pb <- txtProgressBar(min = 0L, max = length(split.chunks)*length(sample.chunks), initial = 0L)  
  }
  for(i in seq_along(split.chunks)){
    splitoutcomes <- list()
    for(j in seq_along(sample.chunks)){
      if(verbose){ setTxtProgressBar(pb,(i-1L)*length(sample.chunks)+j+1L) }
      splitoutcomes[[j]] <-
        rapidsplit(data=data[data[[subjvar]] %fin% sample.chunks[[j]],],
                   subjvar=subjvar,
                   aggvar=aggvar,
                   diffvars=diffvars,
                   stratvars=stratvars,
                   subscorevar=subscorevar,
                   sessionvar=sessionvar,
                   splits=split.chunks[i],
                   aggfunc=aggfunc,
                   errorhandling=errorhandling,
                   standardize=standardize,
                   include.scores=TRUE,
                   verbose=FALSE,
                   check=FALSE)
    }
    # Transferring the relevant data to lists without using double the memory
    h1scores <- h2scores <- keys <- list()
    for(j in seq_along(splitoutcomes)){
      h1scores[[j]] <- splitoutcomes[[j]]$scores$half1
      splitoutcomes[[j]]$scores$half1 <- NULL
      h2scores[[j]] <- splitoutcomes[[j]]$scores$half2
      splitoutcomes[[j]]$scores$half2 <- NULL
      keys[[j]] <- splitoutcomes[[j]]$scores$key
      splitoutcomes[[j]]$scores$key <- NULL
    }
    h1scores <- do.call(rbind,h1scores)
    h2scores <- do.call(rbind,h2scores)
    keys <- do.call(rbind,keys)
    outcomes[[i]] <- list(corstats=corStatsByColumns(h1scores,h2scores))
    if(include.scores){
      outcomes[[i]]$scores <- list(half1=h1scores,half2=h2scores,key=keys)
    }
    rm(h1scores,h2scores,keys)
  }
  if(verbose){close(pb)}
  
  # Merge content
  output <- list()
  half1var <- mean(unlist(lapply(outcomes,\(x){ x$corstats$xvar })))
  half2var <- mean(unlist(lapply(outcomes,\(x){ x$corstats$yvar })))
  covar <- mean(unlist(lapply(outcomes,\(x){ x$corstats$covar })))
  allcors <- spearmanBrown(unlist(lapply(outcomes,\(x){ x$corstats$allcors })))
  output[["r"]] <- spearmanBrown(covar/sqrt(half1var*half2var))
  output[["ci"]] <- quantile(allcors,c(.025,.975))
  output[["allcors"]] <- allcors
  testsize <- mean(countOccur(do.call(paste,data[,c(subjvar,sessionvar),drop=F]))$Count)
  df <- uniqLen(data[,c(subjvar,sessionvar),drop=F]) -
    1 - if(length(sessionvar)>0){ length(allpps) }else{ 1 }
  output[["nobs"]] <- c(sampsize=length(allpps),testsize=testsize,df=df)
  if(length(sessionvar)>0){
    cortype <- "Repeated-Measures"
  }else{
    cortype <- "Between-Subjects"
  }
  output[["type"]] <- cortype
  output[["rcomponents"]] <- list(half1var=half1var,
                                  half2var=half2var,
                                  covar=covar)
  
  if(include.scores){
    output[["scores"]][["half1"]]<-do.call(cbind,lapply(outcomes,\(x)x[["scores"]][["half1"]]))
    for(i in seq_along(outcomes)){ outcomes[[i]][["scores"]][["half1"]]<-NULL }
    output[["scores"]][["half2"]]<-do.call(cbind,lapply(outcomes,\(x)x[["scores"]][["half2"]]))
    for(i in seq_along(outcomes)){ outcomes[[i]][["scores"]][["half2"]]<-NULL }
    output[["scores"]][["key"]]<-outcomes[[1]]$scores$key
    for(i in seq_along(outcomes)){ outcomes[[i]][["scores"]][["key"]]<-NULL }
  }
  
  # Add class
  output<-structure(output,class="rapidsplit")
  
  # Return
  return(output)
}

