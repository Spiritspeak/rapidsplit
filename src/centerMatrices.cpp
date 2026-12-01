

#include <Rcpp.h>
using namespace Rcpp;

// [[Rcpp::export]]
NumericMatrix removePersonMeans(NumericMatrix x, IntegerVector ppvec){
  int tl = x.ncol();
  IntegerVector pps = unique(ppvec);
  int ppct = pps.length();
  NumericMatrix output (x.nrow(),tl);
  
  //Generate ids
  IntegerVector ppid (x.nrow());
  for(int j=0; j<ppct; j++){
    ppid[ppvec == pps[j]] = j;
  }
  
  for(int i=0; i<tl; i++){
    NumericVector currcol = x.column(i);
    for(int j=0; j<ppct; j++){
      LogicalVector key = ppid == j;
      NumericVector currvals = currcol[key];
      currvals = currvals - mean(currvals);
      currcol[key] = currvals;
    }
    output(_,i) = currcol;
  }
  return output;
}


