# Hierarchical item agreement on the matched FY2027 cohort. See README.md.
# logit P(y_ij = 1) = mu_j + country_c + interaction_cj + participant_i.
# Integrate the shared normal participant intercept over each response vector.
# The sum of six separate marginal log likelihoods would discard dependence.
source("R/common.R")
source("R/07b_hmc_functions.R")

hh_data <- function(d) {
  x <- as.matrix(d[paste0("R",7:12)])
  stopifnot(!anyNA(d$ID),!anyDuplicated(d$ID),!anyNA(d$Country),
            all(x[!is.na(x)] %in% 1:4), all(rowSums(!is.na(x))>=4))
  cc <- factor(d$Country)
  y <- !is.na(x) & x>=3
  miss <- drop(is.na(x) %*% 2^(0:5))
  # At most two unavailable items. Group the denominator by country, pattern
  # of available items, and number endorsed. The numerator also needs Y_cj.
  g <- nlevels(cc)
  freq <- matrix(tabulate(as.integer(cc)+g*(rowSums(y)+7*miss),nbins=g*7*64),g)
  ix <- which(freq>0,arr.ind=TRUE)
  mask <- (ix[,2]-1L)%/%7L
  blank <- t(vapply(mask,function(m) c(which(as.logical(intToBits(m)[1:6]))-1L,6L,6L)[1:2],integer(2)))
  group <- cbind(ix[,1]-1L,(ix[,2]-1L)%%7L,blank,freq[ix])
  group <- group[order(group[,1]),,drop=FALSE]
  storage.mode(group) <- "integer"
  Y <- rowsum(1*y,cc)
  N <- rowsum(1*!is.na(x),cc)
  stopifnot(all(N>0),sum(group[,5])==nrow(d),all(Y<=N))
  list(Y=Y,N=N,group=unname(group),countries=levels(cc))
}

hh_compile <- function() {
  need("Rcpp")
  # Integrate f_k(u) = normal(u) exp(k*u) / prod_j(1+exp(eta_j+u)).
  # Missing items cancel their denominators. Expand those one or two factors
  # exactly, so each country requires just seven integrals per evaluation.
  Rcpp::cppFunction('
  NumericVector hh_ll(NumericMatrix eta, NumericMatrix Y, IntegerMatrix tab,
                      double sigma, double step) {
    const int G=eta.nrow();
    NumericVector ans(2+6*G);
    double h=step*std::min(1.,sigma);
    int L=(int)std::ceil(11.*sigma/h);
    std::vector<double> t(2*L+1), w(2*L+1), dw(2*L+1), base(2*L+1);
    for (int i=0;i<=2*L;++i) {
      double u=(i-L)*h, z=u/sigma;
      t[i]=std::exp(u);
      w[i]=h*0.39894228040143268*std::exp(-0.5*z*z)/sigma;
      dw[i]=z*z-1.;
    }
    int row=0;
    for (int c=0;c<G;++c) {
      double e[7]={}, I[7]={}, adj[7]={}, grad[7]={};
      for (int j=0;j<6;++j) {
        e[j]=std::exp(eta(c,j));
        ans[0]+=eta(c,j)*Y(c,j);
        grad[j]=Y(c,j);
      }
      for (int i=0;i<=2*L;++i) {
        double a=t[i], den=1.;
        for (int j=0;j<6;++j) den*=1.+a*e[j];
        double v=base[i]=w[i]/den;
        for (int k=0;k<=6;++k) {I[k]+=v; v*=a;}
      }
      while (row<tab.nrow() && tab(row,0)==c) {
        int k=tab(row,1), j=tab(row,2), l=tab(row,3), n=tab(row,4);
        double m=I[k];
        if (j<6) m+=(e[j]+e[l])*I[k+1];
        if (l<6) m+=e[j]*e[l]*I[k+2];
        ans[0]+=n*std::log(m);
        double a=n/m;
        adj[k]+=a;
        if (j<6) {
          adj[k+1]+=a*(e[j]+e[l]);
          grad[j]+=a*e[j]*I[k+1];
          if (l<6) {
            adj[k+2]+=a*e[j]*e[l];
            double both=a*e[j]*e[l]*I[k+2];
            grad[j]+=both;
            grad[l]+=both+a*e[l]*I[k+1];
          }
        }
        ++row;
      }
      for (int i=0;i<=2*L;++i) {
        double a=t[i], mass=adj[6];
        for(int k=5;k>=0;--k) mass=mass*a+adj[k];
        mass*=base[i];
        ans[1]+=mass*dw[i];
        for(int j=0;j<6;++j) grad[j]-=mass*(a*e[j])/(1.+a*e[j]);
      }
      for(int j=0;j<6;++j) ans[2+j*G+c]=grad[j];
    }
    return ans;
  }',env=environment(hh_compile))
}

hh_target <- function(dat,step=.32) {
  g <- nrow(dat$Y)
  K <- 9L+6L*g
  bad <- list(value=Inf,grad=rep(NA_real_,K))
  function(th) {
    # Numerical guard for runaway proposals well outside the prior scale.
    if (any(!is.finite(th)) || max(abs(th))>80 || th[9]>log(8) ||
        min(th[7:9]) < -25) return(bad)
    mu <- th[1:6]
    s <- exp(th[7:9])
    v <- s*s
    eta <- matrix(th[-(1:9)],g,6)
    ll <- hh_ll(eta,dat$Y,dat$group,s[3],step)
    if (any(!is.finite(ll))) return(bad)
    # Marginalize the country intercept analytically. Country vectors have
    # covariance v[1] 11' + v[2] I, with eigenvalues V and v[2] (five times).
    r <- eta-rep(mu,each=g)
    a <- rowMeans(r)
    dev <- r-a
    V <- v[2]+6*v[1]
    q0 <- 6*sum(a*a)/V
    q1 <- sum(dev*dev)/v[2]
    ge <- dev/v[2]+a/V
    # Half-normal SD scales 1,1,2 and Jacobian for three log SDs.
    prior <- v/c(1,1,4)
    val <- -ll[1]+sum(mu*mu)/12.5+sum(prior)/2-sum(th[7:9])+
      (g*(log(V)+10*th[8])+q0+q1)/2
    gs <- prior-1+c((g-q0)*6*v[1]/V,5*g-q1+(g-q0)*v[2]/V,-ll[2])
    list(value=val,grad=c(mu/6.25-colSums(ge),gs,c(ge)-ll[-(1:2)]))
  }
}

hh_pilot <- function(dat,strong=FALSE) {
  fn <- hh_target(dat)
  eta <- 1.6*qlogis((dat$Y+.5)/(dat$N+1))
  init <- c(colMeans(eta),log(c(.9,.4,2)),c(eta))
  K <- length(init)
  lo <- c(rep(-Inf,6),rep(-5,3),rep(-Inf,K-9))
  hi <- c(rep(Inf,6),rep(log(7),3),rep(Inf,K-9))
  # For the rarer endpoint the joint mode collapses the interaction scale.
  # Optimise the remaining parameters at a working SD of 0.25 log-odds.
  # This fixes only the initialization and metric. Every HMC step below
  # estimates all three scales freely with the original likelihood and priors.
  if (strong) init[8] <- lo[8] <- hi[8] <- log(.25)
  fit <- optim(init,function(x) fn(x)$value,function(x) fn(x)$grad,
    method="L-BFGS-B",lower=lo,upper=hi,
    control=list(factr=if(strong) 100 else 10,maxit=if(strong) 4000L else 1500L))
  q <- fit$par
  if (fit$convergence!=0 || any(q[7:9]<=-4.99) || any(q[7:9]>=log(6.99)))
    stop("Pilot reached a bound or failed to converge.")
  test <- q+.01*sin(seq_len(K))
  exact <- hh_target(dat,.16)(test)
  approx <- fn(test)
  err <- max(abs(exact$grad-approx$grad),abs(exact$value-approx$value))
  fd <- vapply(seq_len(K),function(j) {
    e <- (seq_len(K)==j)*1e-5
    (fn(test+e)$value-fn(test-e)$value)/2e-5
  },numeric(1))
  graderr <- max(abs(fd-approx$grad))
  if (graderr>1e-4 || err>1e-5) stop("Check gradient and quadrature resolution.")
  H <- optimHess(q,function(x) fn(x)$value,function(x) fn(x)$grad)
  if (strong) {
    # Block-diagonal preconditioner in the scale coordinate. 5 contrasts
    # per country give approximate log-SD information 2*5*G.
    H[8,] <- H[,8] <- 0
    H[8,8] <- 10*nrow(eta)
  }
  L <- backsolve(chol(H),diag(K))
  stopifnot(max(abs(crossprod(L,H%*%L)-diag(K)))<1e-5)
  whiten <- function(z) {
    a <- fn(q+drop(L%*%z))
    list(value=a$value,grad=drop(crossprod(L,a$grad)))
  }
  list(center=q,L=L,target=whiten,gradient_error=graderr,grid_error=err)
}
hh_fit <- function(dat,folder,workers=1L,read_only=FALSE,strong=FALSE) {
  stopifnot(workers %in% 1:4)
  seeds <- 20270100L + 1:4
  label <- c(paste0("mu_R",7:12),"log_sd_country","log_sd_item_country","log_sd_person",
             c(outer(dat$countries,paste0("R",7:12),paste,sep="_")))
  spec <- list(version=if(strong) "strong-logit-v2" else "logit-v1",data=dat,seeds=seeds,kept=2000L,warmup=2000L)
  paths <- file.path(folder,paste0("chain_",1:4,".rds"))
  load_chain <- function(k) {
    f <- readRDS(paths[k])
    a <- f$chain
    hh_check_chain(a,spec)
    if (!identical(f$spec,spec) || a$seed!=seeds[k] || a$warmup!=spec$warmup ||
        nrow(a$draws)!=spec$kept || !identical(colnames(a$draws),label) ||
        any(!is.finite(a$draws))) stop("Incompatible or incomplete chain ",k,". Keep separate runs in separate directories.")
    a
  }
  present <- which(file.exists(paths))
  for (k in present) invisible(load_chain(k))
  todo <- setdiff(1:4,present)
  if (length(todo)) {
    if (read_only) stop("Run fit first. Missing chains ",paste(todo,collapse=", "))
    hh_compile()
    p <- hh_pilot(dat,strong)
    write.csv(data.frame(gradient_error=p$gradient_error,grid_error=p$grid_error,
                         warmup=spec$warmup,retained=spec$kept,chains=4L),
              file.path(folder,"pilot.csv"),row.names=FALSE)
    fit_one <- function(k) {
      message("Starting chain ",k," of 4")
      ch <- hmc_chain(p,seeds[k],warmup=spec$warmup,retained=spec$kept)
      colnames(ch$draws) <- label
      tmp <- tempfile("tmp_chain",tmpdir=folder)
      saveRDS(list(spec=spec,chain=ch),tmp,compress=FALSE)
      if (file.exists(paths[k]) || !file.rename(tmp,paths[k])) stop("Could not save chain ",k)
      message("Saved chain ",k)
      TRUE
    }
    ok <- parallel::mclapply(todo,fit_one,mc.cores=min(workers,length(todo)),mc.set.seed=FALSE)
    if (!all(vapply(ok,isTRUE,logical(1)))) stop("A chain failed. Inspect the log, then resume with fit.")
  } else message("Using four saved chains after validating inputs and sampling settings.")
  lapply(1:4,load_chain)
}

hh_study <- function() {
  d <- study()
  x <- as.matrix(d[paste0("R",7:12)])
  stopifnot(nrow(d)==32787L,all(d$Yes),all(d$Age %in% 18:84),
            all(d$Valid==rowSums(!is.na(x))),sum(is.na(x))==3234L,
            sum(complete.cases(x))==30075L,length(unique(d$Country))==50L)
  d
}
hh_folder <- function() dirname(outpath("M4G/hierarchical/chain_1.rds"))
# Integrate all 64 joint response patterns. For k endorsements the shared
# intercept contributes exp(k*u) divided by the same normalizer for every pattern.
hh_probs <- function(eta, s, pat) {
  h <- max(48, ceiling(9*s/.45))
  z <- (-h:h)*(9/h)
  w <- dnorm(z)
  u <- s*z
  e <- exp(u)
  a <- exp(eta)
  den <- 1
  for (j in 1:6) den <- den * (1 + tcrossprod(a[,j],e))
  ints <- (1/den) %*% (exp(outer(u,0:6)) * (w/sum(w)))
  P <- exp(tcrossprod(eta,pat)) * ints[,1+rowSums(pat),drop=FALSE]
  stopifnot(max(abs(rowSums(P)-1)) < 1e-8)
  P
}

hh_report <- function(d, chains, folder) {
  stopifnot(requireNamespace("posterior",quietly=TRUE), !anyDuplicated(d$ID),
            !anyNA(d$Country), length(chains)==4L)
  dir.create(folder,recursive=TRUE,showWarnings=FALSE)
  save_tab <- function(x,name) write.csv(x,file.path(folder,paste0(name,".csv")),
    row.names=FALSE,fileEncoding="UTF-8",na="")
  items <- paste0("R",7:12)
  cc <- factor(d$Country)
  G <- nlevels(cc)
  J <- G*6L
  H <- lapply(chains,function(x) x$draws)
  stopifnot(length(unique(vapply(H,nrow,integer(1))))==1L)
  X <- do.call(rbind,H)
  B <- nrow(X)
  stopifnot(ncol(X)==9+J, all(is.finite(X)))
  nm <- c("sd_country","sd_item_country","sd_person")
  keys <- data.frame(country=rep(levels(cc),6),item=rep(items,each=G))
  colnames(X) <- c(paste0("mu_",items),paste0("log_",nm),
                   paste("eta",keys$country,keys$item,sep="_"))
  cd <- do.call(rbind,lapply(seq_along(chains),function(k) {
    ch <- chains[[k]]
    t <- ch$diagnostics[ch$warmup+seq_len(nrow(ch$draws)),,drop=FALSE]
    err <- t[,"delta_H"]
    data.frame(chain=k,seed=ch$seed,warmup=ch$warmup,kept=nrow(t),
      final_step=tail(t[,"step_size"],1),acceptance=mean(t[,"accepted"]),
      mean_accept_prob=mean(t[,"accept_prob"]),max_abs_energy_error=max(abs(err)),
      n_nonfinite=sum(!is.finite(err)),n_abs_energy_over_100=sum(abs(err)>100,na.rm=TRUE))
  }))
  stopifnot(!anyDuplicated(cd$seed))
  save_tab(cd,"chain_diagnostics")
  sd_draws <- exp(X[,7:9])
  colnames(sd_draws) <- nm
  stats <- t(apply(cbind(X,sd_draws),2,function(v) {
    x <- matrix(v,ncol=length(chains))
    c(mean=mean(v),sd=sd(v),low=unname(quantile(v,.025)),high=unname(quantile(v,.975)),
      rhat=posterior::rhat(x),ess_bulk=posterior::ess_bulk(x),ess_tail=posterior::ess_tail(x))
  }))
  z <- data.frame(parameter=rownames(stats),stats,row.names=NULL)
  z$review <- with(z,!is.finite(rhat+ess_bulk+ess_tail) | rhat>=1.01 |
                       ess_bulk<400 | ess_tail<400)
  save_tab(z,"parameter_diagnostics")
  if (any(z$review) || any(cd$n_nonfinite+cd$n_abs_energy_over_100))
    warning("Review sampling diagnostics before interpreting this fit.")

  # Preserve the original country and missing items for each replicated person.
  y <- as.matrix(d[items])>=3
  n <- nrow(y)
  ok <- !is.na(y)
  r <- rowSums(ok)
  id <- which(ok,arr.ind=TRUE)
  person <- id[,1]
  cell <- as.integer(cc)[person]+G*(id[,2]-1L)
  N <- tabulate(cell,J)
  Y <- tabulate(cell[y[ok]],J)
  stopifnot(all(N>0),all(r>0))
  # For each full response pattern, map observed masks to (answered, endorsed).
  pat <- as.matrix(expand.grid(rep(list(0:1),6)))
  masks <- table(cc,factor(drop(ok %*% 2^(0:5)),levels=0:63))
  key <- 7L*rowSums(pat)+tcrossprod(pat)+1L
  ix <- sort(unique(c(key[colSums(masks)>0,,drop=FALSE])))
  W <- vapply(ix,function(i) c(masks %*% (key==i)),numeric(64*G))
  hist_n <- function(x) tabulate(7L*r+x+1L,49L)[ix]
  obs <- hist_n(rowSums(y,na.rm=TRUE))
  counts <- data.frame(answered=(ix-1)%/%7,endorsed=(ix-1)%%7)
  rate <- rep_y <- matrix(0,B,J)
  expected <- rep_n <- matrix(0,B,length(ix))
  T <- matrix(0,B,4L)
  set.seed(20261230L)
  for (b in seq_len(B)) {
    if (b %% 1000L == 0L) message("Predictive draw ",b," of ",B)
    eta <- matrix(X[b,-(1:9)],G,6)
    s <- sd_draws[b,3]
    P <- hh_probs(eta,s,pat)
    p <- c(P %*% pat)
    rate[b,] <- 100*p
    m <- expected[b,] <- drop(crossprod(W,c(P)))
    # Fresh shared intercept per person, then independent conditional answers.
    u <- rnorm(n,sd=s)
    hit <- runif(length(cell)) < plogis(eta[cell]+u[person])
    yr <- rep_y[b,] <- tabulate(cell[hit],J)
    nr <- rep_n[b,] <- hist_n(tabulate(person[hit],n))
    v <- pmax(N*p*(1-p),1e-10)
    T[b,] <- c(sum((Y-N*p)^2/v),sum((yr-N*p)^2/v),
                sum((obs-m)^2/pmax(m,1e-10)),sum((nr-m)^2/pmax(m,1e-10)))
  }
  bounds <- function(x) t(apply(x,2,quantile,c(.025,.975)))
  report <- function(keys,observed,rep,fit) {
    q <- bounds(rep)
    data.frame(keys,observed_n=observed,fit,predictive_low=q[,1],
      predictive_high=q[,2],outside=observed<q[,1] | observed>q[,2],row.names=NULL)
  }
  ci <- bounds(rate)
  cells <- report(data.frame(keys,valid_n=N),Y,rep_y,data.frame(fitted_pct=colMeans(rate),
                   fitted_low_pct=ci[,1],fitted_high_pct=ci[,2]))
  totals <- report(counts,obs,rep_n,data.frame(fitted_n=colMeans(expected)))
  save_tab(cells,"predictive_cells")
  save_tab(totals,"predictive_counts")
  out <- data.frame(draws=B,cells=J,cells_outside=sum(cells$outside),
    parameter_flags=sum(z$review),posterior_predictive_tail=mean(T[,2]>=T[,1]),
    count_bins=nrow(counts),count_bins_outside=sum(totals$outside),
    count_predictive_tail=mean(T[,4]>=T[,3]),cell_observed_median=median(T[,1]),
    cell_replicated_median=median(T[,2]),count_observed_median=median(T[,3]),
    count_replicated_median=median(T[,4]))
  save_tab(out,"predictive_summary")
  invisible(out)
}

hh_workers <- function() {
  jobs <- as.integer(Sys.getenv("ITHRA_CHAINS","1"))
  cores <- as.integer(Sys.getenv("SLURM_CPUS_PER_TASK",if(nzchar(Sys.getenv("SLURM_JOB_ID"))) "1" else "4"))
  if (!jobs %in% 1:4 || !is.finite(cores) || jobs>cores || (.Platform$OS.type=="windows" && jobs>1L))
    stop("Choose ITHRA_CHAINS between 1 and 4 within your CPU allocation. Use 1 on Windows.")
  jobs
}

hh_check_chain <- function(a,spec) {
  stopifnot(is.matrix(a$diagnostics),is.numeric(a$diagnostics),
            nrow(a$diagnostics)==spec$warmup+spec$kept,
            all(c("accepted","accept_prob","delta_H","step_size","steps") %in% colnames(a$diagnostics)))
}
