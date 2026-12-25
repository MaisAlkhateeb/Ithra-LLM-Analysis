# v4 conditions on the exact answered subset. A response vector is indexed
# by the binary sum of its positive items, with R7 as the least significant bit.
# Each country x mask contributes a multinomial draw to all checks together.
iv4_ppc_compile <- function() {
  Rcpp::cppFunction('
  NumericMatrix iv4_replicate(NumericVector P, IntegerMatrix freq,
                              IntegerVector masks, IntegerVector bits) {
    int G=freq.nrow(), J=6*G, offset[]={0,5,11};
    NumericMatrix result(J+18+15,3); // expected, replicated, cell variance
    double pair_fit[64]={}, pair_rep[64]={};
    for(int h=0;h<freq.ncol();++h) for(int c=0;c<G;++c) {
      int n=freq(c,h), m=masks[h], base=J+offset[bits[m]-4];
      double prob[64], cdf[64], total=0.;
      for(int k=0;k<64;++k) {
        prob[k]=P[c+G*(k+64*h)];
        if(!(prob[k]>=0) || ((k & m)!=k && prob[k]!=0.))
          stop("Invalid joint probability for response mask");
        total+=prob[k];
      }
      if(std::abs(total-1.)>1e-7) stop("Joint probabilities must sum to one");
      if(!n) continue;
      int draws[64]={};
      for(int k=0;k<64;++k) {
        prob[k]/=total;
        cdf[k]=prob[k]+(k ? cdf[k-1] : 0.);
      }
      if(n>=64) {
        R::rmultinom(n,prob,64,draws);
      } else {
        for(int i=0;i<n;++i) {
          int k=std::upper_bound(cdf,cdf+m,R::runif(0.,1.))-cdf;
          ++draws[k];
        }
      }
      double hits[6]={}, sim[6]={};
      for(int k=0;k<=m;++k) {
        if(!prob[k]) continue;
        int bin=base+bits[k];
        double fit=n*prob[k];
        result(bin,0)+=fit; result(bin,1)+=draws[k];
        pair_fit[k]+=fit; pair_rep[k]+=draws[k];
        for(int j=0;j<6;++j) if(k & (1<<j)) {
          hits[j]+=fit; sim[j]+=draws[k];
        }
      }
      for(int j=0;j<6;++j) if(m & (1<<j)) {
        int i=c+G*j;
        result(i,0)+=hits[j]; result(i,1)+=sim[j];
        result(i,2)+=hits[j]*(1.-hits[j]/n);
      }
    }
    int i=J+18;
    for(int j=0;j<5;++j) for(int l=j+1;l<6;++l,++i)
      for(int k=0;k<64;++k) if((k & (1<<j)) && (k & (1<<l))) {
        result(i,0)+=pair_fit[k]; result(i,1)+=pair_rep[k];
      }
    return result;
  }', env=environment(iv4_ppc_compile))
}

iv4_ppc <- function(d,draw_prob,B,out,endpoint) {
  items <- paste0("R",7:12)
  x <- as.matrix(d[items])
  ok <- !is.na(x)
  r <- rowSums(ok)
  stopifnot(endpoint %in% c("1A","1B"),B>=1,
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
  masks <- which(bits>=4L)-1L
  idx <- match(mask,masks)
  freq <- matrix(tabulate(cc+G*(idx-1L),G*length(masks)),G)
  N <- c(freq %*% pat[masks+1L,])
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
  if(!exists("iv4_replicate",mode="function")) iv4_ppc_compile()
  set.seed(20261230L)
  for(b in seq_len(B)) {
    if(b>1) P <- draw_prob(b)
    stopifnot(identical(dimnames(P)[[1]],countries),identical(dim(P),c(G,64L,22L)),
              identical(dimnames(P)[[3]],as.character(masks)))
    a <- iv4_replicate(P,freq,masks,bits)
    fitted[b,] <- a[,1]
    replicated[b,] <- a[,2]
    # Cell variance sums n_cm p_cmj (1-p_cmj) over masks m containing item j.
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
    endpoint=endpoint,version="v4")
  save_tab(s,"summary")
  invisible(s)
}
