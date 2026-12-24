# Optional gender sensitivity with a country random intercept, fit each
# outcome separately. One row per person in each fit. No pooling over items.
source("R/common.R")
need("lme4")
d <- study()
d$Gender <- factor(d$Gender)
if ("Female" %in% levels(d$Gender)) d$Gender <- relevel(d$Gender,ref="Female")
stopifnot(nlevels(d$Gender)==2L, !anyNA(d$Gender), !anyNA(d$Age), !anyNA(d$Country))
d$g <- as.integer(d$Gender==levels(d$Gender)[2])
d$Country <- factor(d$Country)
fit_one <- function(key) {
  keep <- !is.na(d[[key]])
  a <- d[keep,]
  total <- key == "Score"
  a$outcome <- if (total) a[[key]] else as.integer(a[[key]]>=3L)
  f <- outcome ~ g + splines::ns(Age, df=3) + (1 | Country)
  fit <- if (total) lme4::lmer(f,data=a) else lme4::glmer(f,data=a,family=binomial())
  b <- unname(lme4::fixef(fit)["g"])
  se <- sqrt(as.matrix(vcov(fit))["g","g"])
  fun <- if (total) identity else exp
  msg <- fit@optinfo$conv$lme4$messages
  data.frame(outcome=key, n=nrow(a), reference=levels(d$Gender)[1],
             comparison=levels(d$Gender)[2], effect=if (total) "mean difference" else "odds ratio",
             estimate=fun(b), low=fun(b-qnorm(.975)*se), high=fun(b+qnorm(.975)*se),
             singular=lme4::isSingular(fit), convergence=if (length(msg)) paste(msg, collapse=" | ") else "No warnings recorded")
}
write_out(do.call(rbind,lapply(c(paste0("R",7:12),"Score"),fit_one)), "M4H/gender_country_random.csv")
