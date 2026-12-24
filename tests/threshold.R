# Run from the project root with Rscript --vanilla tests/threshold.R.
# Synthetic inputs only. Neither the private cohort nor saved chains are needed.
source("R/07i_threshold.R")
local({
  x <- rbind(c(4,4,4,4,NA,NA),c(3,3,3,3,2,NA),c(3,3,3,1,2,1),
             c(4,4,4,2,NA,NA),c(4,4,4,4,2,NA),c(3,4,4,3,1,2))
  d <- data.frame(ID=1:6,Country=rep(c("B","A"),each=3),Valid=rowSums(!is.na(x)),
                  Region="Test",Age=25,Eligible=TRUE)
  d[items] <- x
  agr <- th_data(d,"2A")
  str <- th_data(d,"2B")
  stopifnot(all(agr$N==1),all(str$N==1),all(agr$Y==matrix(c(0,1,1,1,1,0),2)),
            all(str$Y==matrix(c(0,1,1,0,0,0),2)))

  for (dat in list(agr,str)) for (adjusted in c(FALSE,TRUE)) {
    # Independently evaluate the individual Bernoulli likelihood and log priors.
    q <- c(-.34,if (adjusted) c(-.47,-.23),.12,-.25,log(.72))
    ref <- function(z) {
      s <- exp(tail(z,1))
      u <- tail(z,3)[1:2]
      eta <- z[1]+u[match(d$Country,c("A","B"))]
      lp <- dnorm(z[1],0,2.5,log=TRUE)+dnorm(s,log=TRUE)+log(2*s)+sum(dnorm(u,0,s,log=TRUE))
      if (adjusted) {
        eta <- eta+c(z[2:3],0)[d$Valid-3]
        lp <- lp+sum(dnorm(z[2:3],0,1.5,log=TRUE))
      }
      y <- rowSums(x>=if (dat$endpoint=="2A") 3 else 4,na.rm=TRUE)>=4
      -lp-sum(dbinom(y,1,plogis(eta),log=TRUE))
    }
    fn <- th_target(dat,adjusted)
    alt <- q+.03*sin(seq_along(q))
    fd <- vapply(seq_along(q),function(j) {
      e <- (seq_along(q)==j)*1e-5
      (ref(q+e)-ref(q-e))/2e-5
    },numeric(1))
    stopifnot(abs((ref(q)-ref(alt))-(fn(q)$value-fn(alt)$value))<1e-9,
              max(abs(fd-fn(q)$grad))<1e-7)
  }
  # Grouped Brier and natural log scores must equal direct participant averages,
  # including a held-out stratum with no participants.
  fake <- function(adjusted) {
    z <- cbind(intercept=c(-.6,.1),country_A=c(-.2,.4),country_B=c(.3,-.1))
    if (adjusted) z <- cbind(z,answered_4=c(-1.8,-1),answered_5=c(-.8,-.4))
    list(spec=list(split="train",dat=agr,model=if(adjusted) "hierarchical" else "baseline"),
         chains=list(list(draws=z)))
  }
  test <- th_data(d[-1,],"2A")
  out <- th_score(list(baseline=fake(FALSE),hierarchical=fake(TRUE)),test)
  obs <- c(1,0,0,1,1)
  for (model in c("baseline","hierarchical")) {
    eta <- rbind(c(-.3,-.3,-.8,-.8,-.8),c(0,0,.5,.5,.5))
    if (model=="hierarchical") eta <- eta+rbind(c(-.8,0,-1.8,-.8,0),c(-.4,0,-1,-.4,0))
    p <- colMeans(plogis(eta))
    stopifnot(abs(out$holdout_scores[[paste0("brier_",model)]][1]-mean((obs-p)^2))<1e-12,
              abs(out$holdout_scores[[paste0("logp_",model)]][1]-
                    mean(dbinom(obs,1,p,log=TRUE)))<1e-12)
  }
  stopifnot(nrow(out$holdout_probabilities)==6)
  message("PASS. Both threshold codings, posterior differences, gradients and held-out scores.")
})
