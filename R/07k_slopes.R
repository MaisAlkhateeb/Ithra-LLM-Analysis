# Participant random intercept with six item-specific loadings. The caller
# identifies the common scale and adds priors and any country-level structure.
iv3_groups <- function(y, idx, J) {
  y <- as.matrix(y)
  stopifnot(ncol(y)==6L,nrow(y)>0L,all(is.na(y) | y %in% 0:1),
            all(rowSums(is.na(y))<=2L),length(idx)==nrow(y),length(J)==1L,
            is.finite(J),J>=1L,J==as.integer(J),all(idx %in% seq_len(J)))
  J <- as.integer(J)
  # Each row is one of 3^6 observation patterns. A digit of 2 denotes DK.
  code <- y
  storage.mode(code) <- "integer"
  code[is.na(code)] <- 2L
  counts <- matrix(tabulate(idx+J*drop(code %*% 3^(0:5)),nbins=J*729L),nrow=J)
  ix <- which(counts>0L,arr.ind=TRUE)
  ix <- ix[order(ix[,1],ix[,2]),,drop=FALSE]
  offset <- c(0L,cumsum(tabulate(ix[,1],nbins=J)))
  # The observed probability is the sum of up to four full-pattern
  # probabilities. Index 64 is a zero sentinel after valid indices 0:63.
  patterns <- matrix(64L,nrow(ix),5L)
  patterns[,5] <- counts[ix]
  for (k in unique(ix[,2])) {
    trit <- ((k-1L) %/% 3^(0:5)) %% 3L
    choices <- sum(2^(0:5)[trit==1])
    for (j in which(trit==2)) choices <- c(choices,choices+2^(j-1L))
    rows <- which(ix[,2]==k)
    patterns[rows,seq_along(choices)] <- rep(choices,each=length(rows))
  }
  storage.mode(patterns) <- "integer"
  stopifnot(sum(patterns[,5])==nrow(y))
  list(J=J,patterns=patterns,offset=offset)
}

iv3_compile <- function() {
  if (!requireNamespace("Rcpp",quietly=TRUE)) stop("Install Rcpp first.")
  # Reuse the grid of 64 pattern probabilities at zero intercepts across
  # groups. Retain both the probability integral and its first moment in u.
  # The positive part of each logit gradient follows from pattern moments.
  # Accumulate the negative part once per node using the posterior mass.
  Rcpp::cppFunction('
  NumericVector iv3_kernel(NumericMatrix eta, IntegerMatrix pat, IntegerVector offsets,
                           double sigma, NumericVector a, double step, bool predict) {
    int J=eta.nrow(), n=pat.nrow();
    if (eta.ncol()!=6 || a.size()!=6 || !(sigma>0.) || !(step>0.))
      stop("Invalid discrimination model arguments");
    if (!predict && (pat.ncol()!=5 || offsets.size()!=J+1 ||
                     offsets[0]!=0 || offsets[J]!=n)) stop("Invalid grouped data");
    double scale=1.;
    for (int j=0;j<6;++j) {
      if (!(a[j]>0.) || !std::isfinite(a[j])) stop("Invalid item loading");
      scale=std::max(scale,sigma*a[j]);
    }
    // Integrate on a standard-normal grid. Keep the largest item-logit
    // increment below step. Integer node counts keep the local grid fixed.
    double nodes=std::ceil(10.*scale/step);
    if (!std::isfinite(nodes) || nodes>4096.) stop("Excessive quadrature range");
    int L=(int)nodes, H=2*L+1;
    double h=10./L;
    struct Node { double pos[6],neg[6],u; };
    std::vector<Node> nd(H);
    std::vector<double> coeff(H*64), base(H), prob(H*6);
    for (int i=0;i<H;++i) {
      double z=(i-L)*h;
      Node& q=nd[i];
      q.u=z*sigma;
      double* t=&coeff[i*64];
      t[0]=h*0.39894228040143268*std::exp(-0.5*z*z);
      for (int j=0;j<6;++j) {
        double x=a[j]*q.u, r=std::exp(-std::abs(x)), lo=r/(1.+r),hi=1./(1.+r);
        q.pos[j]=x<0.?lo:hi;
        q.neg[j]=x<0.?hi:lo;
        int bit=1<<j;
        for (int k=0;k<bit;++k) {
          t[k+bit]=t[k]*q.pos[j];
          t[k]*=q.neg[j];
        }
      }
    }
    NumericVector ans(predict ? J*64 : 2+6*J+6);
    double* out=ans.begin();
    for (int g=0;g<J;++g) {
      if (!predict && offsets[g]==offsets[g+1]) continue;
      double e[6], factor[64], I[64]={}, M[64]={}, P[65]={}, adj[64]={};
      factor[0]=1.;
      for (int j=0;j<6;++j) {
        e[j]=std::exp(eta(g,j));
        int bit=1<<j;
        for (int k=0;k<bit;++k) factor[k+bit]=factor[k]*e[j];
      }
      for (int i=0;i<H;++i) {
        const Node& q=nd[i];
        double den=1.;
        for (int j=0;j<6;++j) {
          double pos=e[j]*q.pos[j], d=pos+q.neg[j];
          den*=d;
          if (!predict) prob[i*6+j]=pos/d;
        }
        double b=base[i]=1./den;
        const double* t=&coeff[i*64];
        if (predict) {
          for (int k=0;k<64;++k) I[k]+=t[k]*b;
        } else {
          double bu=b*q.u;
          for (int k=0;k<64;++k) { I[k]+=t[k]*b; M[k]+=t[k]*bu; }
        }
      }
      if (predict) {
        for (int k=0;k<64;++k) out[g+k*J]=factor[k]*I[k];
        continue;
      }
      for (int k=0;k<64;++k) P[k]=factor[k]*I[k];
      if (offsets[g]<0 || offsets[g+1]>n || offsets[g+1]<offsets[g])
        stop("Invalid group offsets");
      for (int r=offsets[g];r<offsets[g+1];++r) {
        int x=pat(r,0),y=pat(r,1),z=pat(r,2),w=pat(r,3);
        if ((unsigned)x>=64 || (unsigned)y>64 || (unsigned)z>64 || (unsigned)w>64)
          stop("Invalid pattern index");
        double p=P[x]+P[y]+P[z]+P[w], freq=pat(r,4);
        out[0]+=freq*std::log(p);
        double s=freq/p;
        adj[x]+=s;
        if (y<64) adj[y]+=s;
        if (z<64) adj[z]+=s; if (w<64) adj[w]+=s;
      }
      double grad[6]={}, slope[6]={};
      for (int k=0;k<64;++k) adj[k]*=factor[k];
      for (int j=0;j<6;++j) {
        int bit=1<<j;
        for (int start=bit;start<64;start+=2*bit) {
          for (int k=start;k<start+bit;++k) {
            grad[j]+=adj[k]*I[k];
            slope[j]+=adj[k]*M[k];
          }
        }
      }
      for (int i=0;i<H;++i) {
        const double* t=&coeff[i*64];
        // Four independent accumulators permit vectorization of the dot product.
        double s0=0.,s1=0.,s2=0.,s3=0.;
        for (int k=0;k<64;k+=4) {
          s0+=t[k]*adj[k]; s1+=t[k+1]*adj[k+1];
          s2+=t[k+2]*adj[k+2]; s3+=t[k+3]*adj[k+3];
        }
        double mass=(s0+s1+s2+s3)*base[i];
        for (int j=0;j<6;++j) {
          double q=mass*prob[i*6+j];
          grad[j]-=q;
          slope[j]-=q*nd[i].u;
        }
      }
      for (int j=0;j<6;++j) {
        out[2+g+j*J]=grad[j];
        out[2+J*6+j]+=a[j]*slope[j];
      }
    }
    // The likelihood depends on the products sigma*a[j] at all nodes.
    if (!predict) for (int j=0;j<6;++j) out[1]+=out[2+J*6+j];
    return ans;
  }',env=environment(iv3_compile))
  invisible(NULL)
}

iv3_ll <- function(eta,data,sigma,a,step=.32) {
  iv3_kernel(eta,data$patterns,data$offset,sigma,a,step,FALSE)
}

iv3_probs <- function(eta,sigma,a,pat) {
  pat <- as.matrix(pat)
  stopifnot(identical(dim(pat),c(64L,6L)),all(pat %in% 0:1))
  cols <- 1L+drop(pat %*% 2^(0:5))
  stopifnot(!anyDuplicated(cols))
  P <- matrix(iv3_kernel(eta,matrix(integer(),0,5),integer(),sigma,a,.32,TRUE),nrow(eta))
  stopifnot(all(is.finite(P)),all(P>=0),max(abs(rowSums(P)-1))<1e-8)
  P[,cols,drop=FALSE]
}
