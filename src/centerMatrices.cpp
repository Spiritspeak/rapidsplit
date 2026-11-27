

#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix removePersonMeans(NumericMatrix x, IntegerVector ppvec){
  int tl = x.ncol();
  IntegerVector pps = unique(ppvec);
  int ppct = pps.length();
  NumericMatrix output (x.nrow(),tl);
  
  for(int i=0; i<tl; i++){
    NumericVector currcol = x.column(i);
    for(int j=0; j<ppct; j++){
      LogicalVector key = ppvec == pps[j];
      NumericVector currvals = currcol[key];
      double currmean = mean(currvals);
      currvals = currvals - currmean;
      currcol[key] = currvals;
    }
    output(_,i) = currcol;
  }
  return output;
}

// [[Rcpp::export]]
NumericMatrix replaceWithPersonMeans(NumericMatrix x, IntegerVector ppvec){
  int tl = x.ncol();
  IntegerVector pps = unique(ppvec);
  int ppct = pps.length();
  NumericMatrix output (x.nrow(),tl);
  
  for(int i=0; i<tl; i++){
    NumericVector currcol = x.column(i);
    for(int j=0; j<ppct; j++){
      LogicalVector key = ppvec == pps[j];
      NumericVector currvals = currcol[key];
      double currmean = mean(currvals);
      currvals = currmean;
      currcol[key] = currvals;
    }
    output(_,i) = currcol;
  }
  return output;
}

