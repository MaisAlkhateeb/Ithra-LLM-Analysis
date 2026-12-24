# Exploratory secondary analyses. One regression per outcome avoids treating
# multiple answers from the same respondent as independent observations.
source("R/common.R")
d <- study()
items <- paste0("R", 7:12)
stopifnot(all(complete.cases(d[c("Age","Country","Gender")])), !anyDuplicated(d$ID))
d$Gender <- droplevels(factor(d$Gender))
stopifnot(nlevels(d$Gender) == 2L)
if ("Female" %in% levels(d$Gender)) d$Gender <- relevel(d$Gender, ref="Female")
d$Country <- factor(d$Country)
stopifnot(nlevels(d$Country) == 50)
fit_gender <- function(key) {
  is_total <- key == "Total"
  a <- d[!is.na(d[[key]]), c("Gender", "Age", "Country", key)]
  a$y <- if (is_total) a[[key]] else as.integer(a[[key]] >= 3)
  a <- droplevels(a)
  a$male_or_second <- as.integer(a$Gender == levels(a$Gender)[2])
  # Use observed age in years and fixed country intercepts. The natural
  # spline allows a curved age effect, even for the 85-year-old respondent.
  fm <- y ~ male_or_second + splines::ns(Age, df=3) + Country
  fit <- if (is_total) lm(fm, data=a) else glm(fm, data=a, family=binomial())
  if (!is_total && !isTRUE(fit$converged)) stop("Logistic failure in ", key)
  if (any(!is.finite(coef(fit)))) stop("Singular fit in ", key)
  X <- model.matrix(fit)
  mu <- fitted(fit)
  w <- if (is_total) rep(1, nrow(X)) else mu * (1-mu)
  # CR1 covariance from country score vectors, with the small-sample correction.
  bread <- solve(crossprod(X, X*w))
  scores <- rowsum(X * (a$y-mu), a$Country, reorder=FALSE)
  G <- nrow(scores)
  N <- nrow(X)
  k <- ncol(X)
  V <- (G/(G-1))*((N-1)/(N-k)) * (bread %*% crossprod(scores) %*% bread)
  b <- unname(coef(fit)["male_or_second"])
  se <- sqrt(V["male_or_second","male_or_second"])
  transform_est <- if (is_total) identity else exp
  ci <- transform_est(b + c(-1, 1) * qt(.975, G-1)*se)
  data.frame(outcome=key, n=N, countries=G,
             reference=levels(a$Gender)[1], comparison=levels(a$Gender)[2],
             effect=if (is_total) "mean difference in points" else "odds ratio for agreement",
             estimate=transform_est(b), low=ci[1], high=ci[2], coefficient=b,
             country_clustered_se=se, df=G-1, p=2*pt(-abs(b/se), df=G-1))
}
gender_summary <- function(key) {
  do.call(rbind, lapply(levels(d$Gender), function(g) {
    vals <- d[[key]][d$Gender == g]
    x <- vals[!is.na(vals)]
    data.frame(outcome=key, gender=g, group_n=length(vals), valid_n=length(x),
               missing_n=sum(is.na(vals)), mean_rating_or_total=mean(x), sd=sd(x),
               agree_n=if (key=="Total") NA_integer_ else sum(x>=3),
               agree_pct=if (key=="Total") NA_real_ else 100*mean(x>=3))
  }))
}
targets <- c(items, "Total")
write_out(do.call(rbind, lapply(targets, gender_summary)), "M4G/gender_descriptive.csv")
ans <- do.call(rbind, lapply(targets, fit_gender))
ans$holm_p_seven <- p.adjust(ans$p, method="holm")
write_out(ans, "M4G/gender_adjusted.csv")
