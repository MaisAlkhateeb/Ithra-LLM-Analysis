# Shared by M4C diagnostics and both imputation methods. Never read imputed
# scores to define eligibility, DK frequency, or the auxiliary variables.
dk_aux <- function(d, x=get_cache("source"), book=get_cache("book"), codes=get_cache("codes")) {
  i <- match(d$ID,x$UniqueID)
  stopifnot(!anyNA(i), !anyDuplicated(i), identical(x$UniqueID,codes$Respondent_ID),
            all(d$Yes & d$AgeOK), all(d$Blank==0L),
            all(c("Q2026SC1","Q2023ET7","QUCLALONELINESS_SCORE") %in% names(x)))
  # Count scalar source questions whose codebook explicitly codes DK.
  # A blank adds no event or opportunity. This differs from the 227-column
  # recode, which drops some country-specific questions and consolidates
  # selected multi-response groups. No DK is inferred from a binary flag.
  # Log every candidate and its coverage so the reference set is auditable.
  lv <- book$levels
  label <- tolower(gsub("[^A-Za-z]","",lv$Label))
  exclude <- c(raw_items,"Q2026_AISCREEN1","Q2026_AISCREEN2","Q2026SC1",
               "Q2023ET8_NEW","Q2023ET8_CMB")
  key <- lv[label=="dontknow" & !(lv$Field %in% exclude),c("Field","Code")]
  stopifnot(!anyDuplicated(key$Field))
  key$Imported <- key$Field %in% names(x)
  key$Recorded_n <- key$DK_n <- NA_integer_
  n <- nrow(d)
  all_dk <- available <- common_dk <- integer(n)
  for (j in which(key$Imported)) {
    value <- x[[key$Field[j]]][i]
    dk <- value %in% key$Code[j]
    key$Recorded_n[j] <- sum(!is.na(value))
    key$DK_n[j] <- sum(dk)
    if (any(dk)) {
      all_dk <- all_dk + dk
      available <- available + !is.na(value)
      if (!anyNA(value)) common_dk <- common_dk + dk
    }
  }
  key$Used <- key$Imported & key$DK_n>0
  key$Common <- key$Used & key$Recorded_n==n
  key$Basis <- ifelse(!key$Imported,"No scalar column in import",
                    ifelse(!key$Used,"No observed DK","Scalar item with observed DK"))
  stopifnot(any(key$Common), all(available>=all_dk), all(available>0))
  pref_code <- function(k) {
    a <- lv$Code[lv$Field==k & label=="prefernottosay"]
    stopifnot(length(a)==1L)
    a
  }
  # Reconstruct UCLA from the three raw items to verify the provider score.
  u <- codes[i,c("UCLA_Lack_Companionship","UCLA_Feel_Left_Out","UCLA_Feel_Isolated")]
  lonely <- x$QUCLALONELINESS_SCORE[i]
  stopifnot(all(lonely==12-rowSums(u)),all(codes$PHQ_Depressed_Mood[i] %in% 1:4),
            all(codes$Social_Connection_Response[i] %in% 1:11),
            all(codes$AI_Familiarity[i] %in% 1:3),all(x$Q2026SC1[i] %in% 1:8),
            all(x$Q2023ET7[i] %in% c(1,2,99)), !anyNA(codes$Income_Harmonized_USD_Band[i]),
            !anyNA(codes$Religious_Affiliation[i]))
  aux <- data.frame(
    Income_declined=codes$Income_Harmonized_USD_Band[i]==pref_code("QINCOME_SUM"),
    Religion_declined=codes$Religious_Affiliation[i]==pref_code("Q2026_RELIGION"),
    Elsewhere=all_dk, Recorded=available, Common_DK=common_dk,
    Familiarity=codes$AI_Familiarity[i], Chat=x$Q2026SC1[i], AI_view=x$Q2023ET7[i],
    Employment=codes$Employment_Status[i], Children=pmin(4,codes$Under18_Children_Count[i]),
    UCLA=lonely, Mood=4-codes$PHQ_Depressed_Mood[i], Connection=codes$Social_Connection_Response[i])
  stopifnot(!anyNA(aux))
  list(data=aux,fields=key)
}

# Binomial regression with country indicators and a country-clustered
# sandwich covariance. The same respondents enter both models.
dk_models <- function(a) {
  z <- data.frame(AnyDK=as.integer(a$DK>0),Country=factor(a$Country),
      Age=relevel(cut(a$Age,c(17,24,34,44,54,64,84),
                      labels=c("18-24","25-34","35-44","45-54","55-64","65-84")),"25-34"),Gender=relevel(factor(a$Gender),"Female"),
      Education=factor(c("Primary","Secondary","Tertiary","Tertiary","Unstated")[a$EdCode],
                       levels=c("Tertiary","Secondary","Primary","Unstated")),
      Employment=factor(c(rep("Working",4),"Student","Retired",rep("Not working",3),
                          "Homemaker","Unstated")[a$Employment],
                        levels=c("Working","Student","Retired","Not working","Homemaker","Unstated")),
      Children=as.integer(a$Children>0),
      Familiarity=factor(a$Familiarity,levels=1:3,labels=c("Very","Somewhat","Not very")),
      Chat=factor(ceiling(a$Chat/2)+(a$Chat==8),levels=1:5,
                  labels=c("Daily","Weekly","Monthly","Less than monthly","DK")),
      Refused=as.integer(a$Income_declined | a$Religion_declined),
      LogOtherDK=log1p(a$Elsewhere),LogRecorded=log(a$Recorded))
  stopifnot(!anyNA(z))
  base <- AnyDK ~ Chat + Familiarity + Refused + Employment + Education +
                    Children + Age + Gender + Country
  fit <- function(f,tag) {
    obj <- glm(f,family=binomial(),data=z,na.action=na.fail,x=TRUE)
    stopifnot(obj$converged,!anyNA(coef(obj)))
    # Independent clusters. CR1 finite-sample correction for the number
    # of countries. Show intervals for individual-level coefficients only.
    scores <- rowsum(obj$x * (z$AnyDK - fitted(obj)),z$Country)
    g <- nrow(scores)
    bread <- vcov(obj)
    se <- sqrt(colSums((scores %*% bread)^2) * g/(g-1))
    keep <- !grepl("^Country|Intercept",names(coef(obj)))
    b <- coef(obj)[keep]
    delta <- qnorm(.975)*se[keep]
    data.frame(Model=tag,N=nrow(z),Countries=g,Term=names(b),OR=exp(b),
               Low95=exp(b-delta),High95=exp(b+delta),row.names=NULL)
  }
  rbind(fit(base,"Demographics and AI use"),
        fit(update(base,. ~ . + LogOtherDK + LogRecorded),"Also DK and recorded fields elsewhere"))
}

# Replay the empirical missing-item patterns on complete responses. Integrate
# over every pattern weighted by frequency rather than taking one random draw.
# This checks sensitivity to masking, not the unknown values of real DKs.
dk_masking <- function(ratings) {
  x <- as.matrix(ratings)
  full <- x[complete.cases(x),,drop=FALSE]
  y <- rowMeans(full)
  agree <- rowSums(full>=3)>=4
  strong <- rowSums(full==4)>=4
  k <- rowSums(is.na(x))
  compare <- function(masked) {
    pat <- is.na(x[k %in% masked,,drop=FALSE])
    patterns <- unique(pat)
    key <- function(p) drop(p %*% 2^(seq_len(ncol(p))-1L))
    freq <- tabulate(match(key(pat),key(patterns)),nrow(patterns))
    prob <- freq/sum(freq)
    keep <- t(1L-patterns)
    masked_mean <- sweep(full %*% keep,2,colSums(keep),"/")
    masked_agree <- (full>=3) %*% keep >=4
    masked_strong <- (full==4) %*% keep >=4
    expectation <- function(v) sum(colMeans(v)*prob)
    mu <- expectation(masked_mean)
    centered <- y-mean(y)
    rho <- expectation(centered*(masked_mean-mu)) /
      sqrt(mean(centered^2)*expectation((masked_mean-mu)^2))
    data.frame(Hidden_items=paste(masked,collapse=" or "),Complete_n=nrow(full),
      Pattern_source_n=sum(freq),Distinct_patterns=length(freq),Correlation=rho,
      Mean_change=mu-mean(y),RMSE=sqrt(expectation((masked_mean-y)^2)),
      Agree_same_pct=100*expectation(agree==masked_agree),
      Agree_full_pct=100*mean(agree),Agree_masked_pct=100*expectation(masked_agree),
      Strong_same_pct=100*expectation(strong==masked_strong),
      Strong_full_pct=100*mean(strong),Strong_masked_pct=100*expectation(masked_strong))
  }
  do.call(rbind,lapply(list(1L,2L,1:2),compare))
}
