# Full-sample checks. The low bit denotes R7, the high bit R12. Within a
# country and observed mask, independent draws of a joint six-item pattern
# have multinomial counts. The same replicated people enter all three checks.
iv_ppc_compile <- function() {
  Rcpp::cppFunction('
  NumericMatrix iv_replicate(NumericVector P, IntegerMatrix masks,
                             NumericMatrix valid, IntegerVector bits) {
    int G=masks.nrow()/3, J=6*G, offset[]={0,5,11};
    NumericMatrix result(J+18+15,3); // expected, replicated, cell variance
    double pair_fit[64]={}, pair_rep[64]={};
    for(int r=0;r<3;++r) for(int c=0;c<G;++c) {
      int row=c+G*r;
      double prob[64], cdf[64], total=0, fit[64]={}, rep[64]={};
      for(int k=0;k<64;++k) {
        prob[k]=P[c+G*(k+64*r)];
        if(!(prob[k]>=0)) stop("Invalid joint probability");
        total+=prob[k];
      }
      if(std::abs(total-1.)>1e-7) stop("Joint probabilities must sum to one");
      for(int k=0;k<64;++k) {
        prob[k]/=total;
        cdf[k]=prob[k]+(k ? cdf[k-1] : 0.);
      }
      for(int m=0;m<64;++m) {
        int n=masks(row,m);
        if(!n) continue;
        for(int k=0;k<64;++k) fit[k&m]+=n*prob[k];
        if(n>=64) {
          int draws[64];
          R::rmultinom(n,prob,64,draws);
          for(int k=0;k<64;++k) rep[k&m]+=draws[k];
        } else {
          for(int i=0;i<n;++i) {
            int k=std::upper_bound(cdf,cdf+63,R::runif(0.,1.))-cdf;
            ++rep[k&m];
          }
        }
      }
      double hits[6]={}, sim[6]={};
      for(int k=0;k<64;++k) {
        if(!fit[k] && !rep[k]) continue;
        int bin=J+offset[r]+bits[k];
        result(bin,0)+=fit[k]; result(bin,1)+=rep[k];
        pair_fit[k]+=fit[k]; pair_rep[k]+=rep[k];
        for(int j=0;j<6;++j) if(k & (1<<j)) {
          hits[j]+=fit[k]; sim[j]+=rep[k];
        }
      }
      for(int j=0;j<6;++j) if(valid(row,j)>0) {
        int i=c+G*j;
        result(i,0)+=hits[j]; result(i,1)+=sim[j];
        result(i,2)+=hits[j]*(1.-hits[j]/valid(row,j));
      }
    }
    int i=J+18;
    for(int j=0;j<5;++j) for(int l=j+1;l<6;++l,++i)
      for(int k=0;k<64;++k) if((k & (1<<j)) && (k & (1<<l))) {
        result(i,0)+=pair_fit[k]; result(i,1)+=pair_rep[k];
      }
    return result;
  }', env=environment(iv_ppc_compile))
}

iv_ppc <- function(d,draw_prob,B,out,endpoint,version) {
  items <- paste0("R",7:12)
  x <- as.matrix(d[items])
  ok <- !is.na(x)
  r <- rowSums(ok)
  stopifnot(endpoint %in% c("1A","1B"),version %in% c("v2","v3"),B>=1,
            all(x[ok] %in% 1:4),all(r %in% 4:6),all(r==d$Valid),!anyNA(d$Country))
  y <- ok & (if(endpoint=="1A") x>=3 else x==4)
  P <- draw_prob(1L)
  countries <- dimnames(P)[[1]]
  G <- length(countries)
  cc <- match(d$Country,countries)
  stopifnot(!anyDuplicated(countries),!anyNA(cc),all(tabulate(cc,G)>0))
  pat <- as.matrix(expand.grid(rep(list(0:1),6)))
  bits <- as.integer(rowSums(pat))
  mask <- drop(ok %*% 2^(0:5))
  masks <- matrix(tabulate(cc+G*(r-4+3*mask),3*G*64),3*G)
  valid <- masks %*% pat
  N <- c(rowsum(valid,rep(seq_len(G),3)))
  Y <- c(rowsum(1*y,cc))
  stopifnot(all(N>0),all(N==c(rowsum(1*ok,cc))))
  bins <- data.frame(answered=rep(4:6,5:7),endorsed=sequence(5:7)-1L)
  hist <- tabulate(c(1,6,12)[r-3]+rowSums(y),18)
  ij <- combn(6,2)
  both <- function(z) colSums(z[,ij[1,]] & z[,ij[2,]])
  pairs <- data.frame(item1=items[ij[1,]],item2=items[ij[2,]],valid_n=both(ok))
  keys <- data.frame(country=rep(countries,6),item=rep(items,each=G),valid_n=N)
  cell <- seq_len(6*G)
  count <- 6*G+seq_len(18)
  pair <- 6*G+18+seq_len(15)
  fitted <- replicated <- matrix(0,B,6*G+33)
  T <- matrix(0,B,4)
  if(!exists("iv_replicate",mode="function")) iv_ppc_compile()
  set.seed(20261230L)
  for(b in seq_len(B)) {
    if(b>1) P <- draw_prob(b)
    stopifnot(identical(dimnames(P)[[1]],countries),identical(dim(P),c(G,64L,3L)))
    a <- iv_replicate(P,masks,valid,bits)
    fitted[b,] <- a[,1]
    replicated[b,] <- a[,2]
    # Conditional on the masks, cell variance is sum_r N_cjr p_cjr (1-p_cjr).
    v <- pmax(a[cell,3],1e-10)
    m <- a[count,1]
    T[b,] <- c(sum((Y-a[cell,1])^2/v),sum((a[cell,2]-a[cell,1])^2/v),
                sum((hist-m)^2/pmax(m,1e-10)),sum((a[count,2]-m)^2/pmax(m,1e-10)))
  }
  save_tab <- function(x,name) write.csv(x,file.path(out,paste0("predictive_",name,".csv")),
                                        row.names=FALSE,fileEncoding="UTF-8",na="")
  bounds <- function(x) t(apply(x,2,quantile,c(.025,.975)))
  report <- function(keys,obs,idx,fit=data.frame(fitted_n=colMeans(fitted[,idx,drop=FALSE]))) {
    q <- bounds(replicated[,idx,drop=FALSE])
    data.frame(keys,observed_n=obs,fit,predictive_low=q[,1],predictive_high=q[,2],
               outside=obs<q[,1] | obs>q[,2],row.names=NULL)
  }
  rate <- sweep(100*fitted[,cell,drop=FALSE],2,N,"/")
  ci <- bounds(rate)
  cells <- report(keys,Y,cell,data.frame(fitted_pct=colMeans(rate),
                    fitted_low_pct=ci[,1],fitted_high_pct=ci[,2]))
  totals <- report(bins,hist,count)
  joint <- report(pairs,both(y),pair)
  save_tab(cells,"cells")
  save_tab(totals,"counts")
  save_tab(joint,"pairs")
  path <- file.path(out,"parameter_diagnostics.csv")
  flags <- if(file.exists(path)) sum(read.csv(path)$review) else NA_integer_
  s <- data.frame(draws=B,cells=nrow(cells),cells_outside=sum(cells$outside),
    parameter_flags=flags,posterior_predictive_tail=mean(T[,2]>=T[,1]),
    count_bins=nrow(totals),count_bins_outside=sum(totals$outside),
    count_predictive_tail=mean(T[,4]>=T[,3]),cell_observed_median=median(T[,1]),
    cell_replicated_median=median(T[,2]),count_observed_median=median(T[,3]),
    count_replicated_median=median(T[,4]),pairs=nrow(joint),pairs_outside=sum(joint$outside),
    endpoint=endpoint,version=version)
  save_tab(s,"summary")
  invisible(s)
}
