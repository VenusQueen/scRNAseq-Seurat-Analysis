# Portable supplementary QC helpers; not copied instructor notebook code.
qc_thresholds <- function(features, counts, mt) {
  stopifnot(length(features)==length(counts), length(counts)==length(mt),
            length(mt)>0, all(is.finite(c(features,counts,mt))))
  bounds <- function(x) median(x)+c(-1,1)*4*mad(x,constant=1)
  f <- bounds(features); n <- bounds(counts); m <- bounds(mt)
  list(feature_lower=f[1],feature_upper=f[2],count_lower=n[1],
       count_upper=n[2],mt_upper=m[2])
}
qc_keep <- function(features, counts, mt, thresholds, legacy=FALSE) {
  lower <- if (legacy) thresholds$count_lower else thresholds$feature_lower
  features > lower & features < thresholds$feature_upper & mt < thresholds$mt_upper
}
pc_choice <- function(sd, legacy=FALSE) {
  stopifnot(length(sd)>=2, all(is.finite(sd)), all(sd>=0), sum(sd)>0)
  weights <- if (legacy) sd else sd^2
  pct <- weights/sum(weights)*100
  candidates <- which(cumsum(pct)>90 & pct<5)
  if(length(candidates)==0) return(length(sd))
  max(2L,candidates[1])
}
