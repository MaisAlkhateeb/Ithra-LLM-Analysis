# Optional regression companion to the two descriptive prevalence models.
# The gender contrast is male versus female, adjusted for age and country.
# These are participant-level regressions, distinct from country-mean rates.
source("R/common.R")
source("R/04p_paired.R")
local({
  d <- study(weights=TRUE)
  z <- paired_rows(d)
  stopifnot(nrow(d)==nrow(z), nrow(d)==32787L, all(d$Gender %in% c("Female","Male")))
  fit_pair <- function(model,outcome,endpoint,response,continuous=FALSE) {
    keep <- !is.na(response)
    # As in M4G, set the spline knots using the valid cases for this outcome.
    # Construct the design once so it stays fixed across both weightings.
    X <- model.matrix(~Male + splines::ns(Age,df=3) + factor(Country),
               data=transform(d[keep,],Male=as.integer(Gender=="Male")))
    y <- as.numeric(response[keep])
    country <- d$Country[keep]
    n <- nrow(X)
    p <- ncol(X)
    g <- length(unique(country))
    if (!continuous) stopifnot(all(y %in% 0:1))
    stopifnot(g==50, all(is.finite(X)),n>p)
    # The two fits differ only in their case weights. CR1 uses countries as
    # independent clusters and permits dependence within each country.
    one <- function(w,kind) {
      fit <- if(continuous) lm.wfit(X,y,w) else
        glm.fit(X,y,weights=w,family=quasibinomial(link="logit"))
      stopifnot(fit$rank==p, all(is.finite(fit$coefficients)),
                continuous || isTRUE(fit$converged))
      mu <- fit$fitted.values
      h <- if (continuous) w else w*mu*(1-mu)
      # Only the variance for the specified gender coefficient is needed.
      j <- match("Male",colnames(X))
      column <- solve(crossprod(X,h*X),diag(p)[,j])
      score <- rowsum(X*(w*(y-mu)),country,reorder=FALSE)
      se <- sqrt(g/(g-1)*(n-1)/(n-p)*sum((score %*% column)^2))
      b <- unname(fit$coefficients[j])
      scale <- if (continuous) identity else exp
      ci <- scale(b+c(-1,1)*qt(.975,g-1)*se)
      data.frame(Model=model,Outcome=outcome,Endpoint=endpoint,Weighting=kind,
          N=n,Countries=g,Effect=if(continuous) "Mean difference" else "Odds ratio",
          Estimate=scale(b),Low_95=ci[1],High_95=ci[2],Coefficient=b,
          Cluster_SE=se,P=2*pt(-abs(b/se),g-1))
    }
    rbind(one(rep(1,n),"Unweighted"),one(d$Weight[keep],"allwt"))
  }
  results <- list(fit_pair(1,"Score","Mean rating",d$Score,TRUE))
  for (nm in items) {
    results <- c(results,list(fit_pair(1,nm,"Agree",d[[nm]]>=3),
                              fit_pair(1,nm,"Strong",d[[nm]]==4)))
  }
  tab <- do.call(rbind,c(results,list(fit_pair(2,"At least four","Agree",z$Agree),
                                      fit_pair(2,"At least four","Strong",z$Strong))))
  tab$Holm_p <- ave(tab$P,tab$Weighting,FUN=function(v) p.adjust(v,"holm"))
  stopifnot(nrow(tab)==30,all(tab$N[seq(1,29,2)]==tab$N[seq(2,30,2)]))
  write_out(tab,"M4G/paired_gender_adjusted.csv")
})
