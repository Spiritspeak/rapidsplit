
# Helper functions used by rapidsplit() and associated methods.

mf<-function(x,digits=2){
  s<-format(round(x,digits=digits),
            digits=ifelse(digits!=0,digits,getOption("digits")),
            drop0trailing=T,scientific=F,nsmall=digits)
  s<-sub("(?<![0-9])0+(?=\\.)", "",s, perl = TRUE)
  return(s)
}

runlengths <- function(x) {
  n <- length(x)
  if (n == 0L) return(integer())
  y <- x[-1L] != x[-n]
  i <- c(which(y), n)
  return(diff(c(0L, i)))
}

cols2ids <- function(df){
  for(col in seq_along(df)){
    df[,col] <- as.numeric(as.factor(df[[col]]))
  }
  df
}

clamp.range <- function(x){
  x[x==min(x)] <- -1
  x[x==max(x)] <- 1
  x
}

# takes vector input
makeCustomAggregator <- function(fun){
  function(x,mask){
    out <- numeric(ncol(mask))
    for(i in seq_len(ncol(mask))){
      out[i] <- fun(x[mask[,i,drop=T]])
    }
    return(out)
  }
}

# takes matrix input
makeCustomAggregator2 <- function(fun){
  function(x,mask){
    out <- numeric(ncol(mask))
    for(i in seq_len(ncol(mask))){
      out[i] <- fun(x[mask[, i, drop=T],i])
    }
    return(out)
  }
}

datachecker<-function(data,subjvar,diffvars,stratvars,subscorevar,sessionvar,aggvar,
                      errorhandling,standardize){
  if(!is.data.frame(data)){
    stop("Input dataset not a data.frame.")
  }
  if(length(subjvar)!=1L || length(aggvar)!=1L || !is.character(subjvar) || !is.character(aggvar)){
    stop("Arguments subjvar and aggvar must be character vectors of length 1.")
  }
  if(length(subscorevar)>1L){
    stop("Can only specify 1 subscorevar.")
  }else if(length(subscorevar)==1L){
    if(!is.character(subscorevar)){
      stop("Argument subscorevar must be a character vector.")
    }
  }
  if(length(sessionvar)>1L){
    stop("Can only specify 1 sessionvar")
  }else if(length(sessionvar)==1L){
    if(!is.character(sessionvar)){
      stop("Argument sessionvar must be a character vector.")
    }
  }
  if(length(diffvars)>0L){
    if(!is.character(diffvars)){
      stop("Argument diffvars must be a character vector.")
    }
  }
  if(length(stratvars)>0L){
    if(!is.character(stratvars)){
      stop("Argument stratvars must be a character vector.")
    }
  }
  if(!is.numeric(data[[aggvar]])){
    stop("The variable specified by aggvar must be numeric.")
  }
  
  if(!all(c(subjvar,aggvar,diffvars,stratvars,subscorevar,sessionvar,
            errorhandling$blockvar,errorhandling$errorvar) %fin% names(data))){
    stop("Not all specified columns present in data.")
  }
  if(length(intersect(diffvars,stratvars))>0L){
    stop("Cannot have a variable specified as both diffvars and stratvars: ",
         intersect(diffvars,stratvars))
  }
  if(length(intersect(subscorevar,stratvars))>0L){
    stop("Cannot have a variable specified as both subscorevar and stratvars: ",
         intersect(subscorevar,stratvars))
  }
  if(length(intersect(diffvars,subscorevar))>0L){
    stop("Cannot have a variable specified as both diffvars and subscorevar: ",
         intersect(diffvars,subscorevar))
  }
  if(anyDuplicated(c(subjvar,aggvar,diffvars,stratvars,
                     subscorevar,sessionvar,errorhandling$errorvar))){
    stop("Cannot have the same variable specified more than once among ",
         "subjvar, diffvars, stratvars, aggvar, subscorevar, sessionvar, ",
         "or errorhandling$errorvar.")
  }
  
  if(anyNA(data[[aggvar]])){
    stop(sum(is.na(data[[aggvar]]))," missing values present in variable to be aggregated.",
         " Please remove them first.")
  }
  if(!is.numeric(data[[aggvar]])){
    stop("Aggregation variable is not numeric.")
  }
  
  # Confirm that diffvars have only 2 values each
  nvalues<-sapply(data[,diffvars,drop=FALSE],uniqLen)
  if(any(nvalues!=2L)){
    stop("Less or more than 2 unique values present in diffvars ",diffvars[nvalues!=2L],
         ". The variables specified by this argument should feature two unique values, ",
         "indicating which condition (the lower value) ",
         "will be subtracted from the other (the higher value).")
  }
  # Confirm each participant has more than 1 session
  if(!is.null(sessionvar)){
    subjsesspairs<-funique(data[,c(subjvar,sessionvar)])
    subjsesscounts<-countOccur(subjsesspairs[[subjvar]])
    if(any(subjsesscounts$Count==1)){
      stop("One or more participants have only one session. ",
           "this means their within-subject reliability cannot be computed. ",
           "Please exclude them first: ",
           toString(subjsesscounts$Variable[subjsesscounts$Count==1]))
    }
  }
  # Confirm each unique combination of conditions has at least one datapoint per 
  # score to be computed
  condpairs<-funique(data[,c(subjvar,sessionvar,subscorevar,diffvars),drop=FALSE])
  condcounts<-countOccur(condpairs[,c(subjvar,sessionvar,subscorevar),drop=FALSE])
  absentconds<-condcounts[condcounts$Count!=2L^length(diffvars),]
  if(nrow(absentconds)>0){
    stop("Some participants do not have data for all specified pairs of diffvars: ",
         paste0(
           if(length(subscorevar)>0){
             paste0("subscore ",absentconds[[subscorevar]]," of ")
           },
           if(length(sessionvar)>0){
             paste0("session ",absentconds[[sessionvar]]," of ")
           },
           "participant ",absentconds[[subjvar]],
           collapse=", "))
  }
  
  # Confirm at least 2 datapoints exist per condition per score (1 for each half)
  condcounts<-countOccur(data[,c(subjvar,sessionvar,subscorevar,diffvars),drop=FALSE])
  smallconds<-condcounts[condcounts$Count<2L,]
  if(nrow(smallconds)>0){
    smallconds <- funique(smallconds[,c(subjvar,sessionvar,subscorevar)])
    stop("Some participants have insufficient data (<2 obs) in 1 or more conditions",
         " specified by pairs of diffvars: ",
         paste0(
           if(length(subscorevar)>0){
             paste0("subscore ",smallconds[[subscorevar]]," of ")
           },
           if(length(sessionvar)>0){
             paste0("session ",smallconds[[sessionvar]]," of ")
           },
           "participant ",smallconds[[subjvar]],
           collapse=", "))
  }
  
  if(standardize){
    # Confirm at least 4 datapoints exist per score (2 per half) for computing SDs
    dataperscore<-countOccur(data[,c(subjvar,sessionvar,subscorevar),drop=FALSE])
    smalldataperscore <- dataperscore[dataperscore$Count<4L,]
    if(nrow(smalldataperscore)>0){
      stop("Some participants have insufficient data (<4 obs) to compute standard deviations from: ",
           paste0(
             if(length(subscorevar)>0){
               paste0("subscore ",smalldataperscore[[subscorevar]]," of ")
             },
             if(length(sessionvar)>0){
               paste0("session ",smalldataperscore[[sessionvar]]," of ")
             },
             "participant ",smalldataperscore[[subjvar]],
             collapse=", "))
    }
    
    # Confirm at least 2 UNIQUE datapoints exist per score for computing non-zero SDs
    indices<-do.call(paste,data[,c(subjvar,sessionvar,subscorevar),drop=FALSE])
    nuniques<-cbind(data[,c(subjvar,sessionvar,subscorevar),drop=FALSE],
                    .nuniques=ave(data[[aggvar]],indices,FUN=uniqLen))
    toofew<-nuniques[nuniques[[".nuniques"]]<2L,]
    if(nrow(toofew)>0){
      stop("Some participants have less than 2 unique values",
           " in the dependent variable, preventing the computation of standard deviations: ",
           paste0(
             if(length(subscorevar)>0){
               paste0("subscore ",toofew[[subscorevar]]," of ")
             },
             if(length(sessionvar)>0){
               paste0("session ",toofew[[sessionvar]]," of ")
             },
             "participant ",toofew[[subjvar]],
             collapse=", "))
    }
  }
}

checkerrorhandling <- function(x){
  if(length(x$type)>1L){
    x$type<-x$type[1L]
  }
  if(length(x$type)==0L){
    x$type<-"none"
  }
  missings<-setdiff(c("errorvar","blockvar"),names(x))
  missings<-vector(mode="list",length=length(missings)) |> setNames(missings)
  x<-c(x,missings)
  if(length(x$fixedpenalty)==0L){
    x$fixedpenalty<-600
  }
  return(x)
}
