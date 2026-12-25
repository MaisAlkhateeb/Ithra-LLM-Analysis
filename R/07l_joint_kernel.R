# The joint model conditions on each observed-item mask. A DK has no bit
# in the mask and cannot add a state to the log partition function.
iv4_compile <- function() {
  if (!requireNamespace("Rcpp",quietly=TRUE)) stop("Install Rcpp first.")
  Rcpp::cppFunction('
  NumericVector iv4_kernel(NumericMatrix eta, NumericMatrix offset, NumericMatrix N, bool prob) {
    const int G=eta.nrow();
    if (eta.ncol()!=6 || offset.nrow()!=22 || offset.ncol()!=64 ||
        N.nrow()!=G || N.ncol()!=22) stop("Invalid joint kernel dimensions");
    NumericVector ans(prob ? G*64*22 : 1+G*6+22*64);
    double *out=ans.begin();
    // Enumerate submasks once. Only 496 of the 1408 mask-pattern pairs
    // are possible. Pack each row contiguously and center its offsets.
    struct Row { int size, k[64]; double shift, weight[64], grad[64]; };
    Row rows[22]={};
    int m=0;
    for (int mask=0;mask<64;++mask) {
      int bits=0;
      for (int b=mask;b;b&=b-1) ++bits;
      if (bits<4) continue;
      Row& r=rows[m];
      r.shift=offset(m,0);
      for (int k=mask;;k=(k-1)&mask) {
        r.k[r.size++]=k;
        r.shift=std::max(r.shift,offset(m,k));
        if (k==0) break;
      }
      for (int i=0;i<r.size;++i)
        r.weight[i]=std::exp(offset(m,r.k[i])-r.shift);
      ++m;
    }
    for (int g=0;g<G;++g) {
      // The country component factorizes into six binary contributions.
      // Center by the best unrestricted pattern to avoid overflow.
      double country[64],shift=0.,mass[64]={};
      country[0]=1.;
      for (int j=0;j<6;++j) {
        double x=eta(g,j),v=std::exp(-std::abs(x));
        int bit=1<<j;
        if (x>0) {
          shift+=x;
          for (int k=0;k<bit;++k) {country[k+bit]=country[k]; country[k]*=v;}
        } else {
          for (int k=0;k<bit;++k) country[k+bit]=country[k]*v;
        }
      }
      for (int m=0;m<22;++m) {
        double n=N(g,m);
        if (!prob && n==0.) continue;
        Row& r=rows[m];
        double w[64],den=0.,center=shift+r.shift;
        for (int i=0;i<r.size;++i) {
          double v=country[r.k[i]]*r.weight[i];
          den+=v;
          w[i]=v;
        }
        // Extremely separated logits can put the two centers on different
        // patterns. In that rare case recenter the combined log weights.
        if (den<1e-220) {
          center=R_NegInf;
          for (int i=0;i<r.size;++i) {
            int k=r.k[i];
            double x=offset(m,k);
            for (int j=0;j<6;++j) if (k & (1<<j)) x+=eta(g,j);
            w[i]=x;
            center=std::max(center,x);
          }
          den=0.;
          for (int i=0;i<r.size;++i) {w[i]=std::exp(w[i]-center); den+=w[i];}
        }
        if (prob) {
          double inv=1./den;
          for (int i=0;i<r.size;++i) out[g+G*(r.k[i]+64*m)]=w[i]*inv;
        } else {
          out[0]+=n*(center+std::log(den));
          double scale=n/den;
          for (int i=0;i<r.size;++i) {
            double z=w[i]*scale;
            mass[r.k[i]]+=z;
            r.grad[i]+=z;
          }
        }
      }
      if (!prob) for (int j=0;j<6;++j) {
        int bit=1<<j;
        double s=0.;
        for (int start=bit;start<64;start+=2*bit)
          for (int k=start;k<start+bit;++k) s+=mass[k];
        out[1+g+j*G]=s;
      }
    }
    if (!prob) for (int m=0;m<22;++m) {
      const Row& r=rows[m];
      for (int i=0;i<r.size;++i) out[1+G*6+m+22*r.k[i]]=r.grad[i];
    }
    return ans;
  }',env=environment(iv4_compile))
  invisible(NULL)
}
