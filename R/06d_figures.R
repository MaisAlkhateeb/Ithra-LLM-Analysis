# Manuscript tables and figures. Run after 05a, 06a and 06c.
# Uses the current age-eligible sample and raw counts throughout.
source("R/common.R")
source("R/05_ordinal_functions.R")
read_result <- function(path) {
  f <- outpath(path)
  if (!file.exists(f)) stop("Run 05a, 06a and 06c first. Missing ", f)
  csv_in(f)
}
d <- study()
x <- responses(d)
co <- read_result("M4F/pair_estimates.csv")
int <- read_result("M4F/relative_integration.csv")
bp <- read_result("M4F/country_bootstrap_pairs.csv")
bi <- read_result("M4F/country_bootstrap_contrasts.csv")
rel <- read_result("M4E/reliability.csv")
diag_items <- read_result("M4E/item_diagnostics.csv")
pa <- read_result("M4E/parallel_analysis.csv")
stopifnot(identical(co$Pair,pair_ids), nrow(d) == rel$Eligible,
          sum(complete.cases(x)) == rel$Complete)
for (j in 1:15) stopifnot(co$Valid[j] == sum(complete.cases(x[,ipairs[,j]])))
mm <- lapply(co[,c("Polychoric","Tetrachoric","Pearson","Spearman")],pair_matrix)
labels <- c("Strongly disagree","Somewhat disagree","Somewhat agree","Strongly agree")
marg <- do.call(rbind, lapply(llm_items,function(j) {
  v <- tabulate(x[,j],4)
  data.frame(Item=j,Score=1:4,Response=labels,Count=v,Valid=sum(v),Percent=100*v/sum(v))
}))
write_out(marg,"M4F/Table_05_item_marginals.csv")
t4 <- counts4(x,2,6)
t2 <- binary_counts(counts4(x,1,2))
total <- function(a,what,file) {
  z <- addmargins(a)
  dimnames(z) <- list(c(what,"Total"),c(what,"Total"))
  write_out(data.frame(R8_by_R12=rownames(z),z,row.names=NULL,check.names=FALSE),paste0("M4F/",file,".csv"))
}
total(t4,labels,"Table_06a_R8_R12_counts")
total(100*t4/sum(t4),labels,"Table_06b_R8_R12_percent")
write_out(data.frame(R7=rep(0:1,2),R8=rep(0:1,each=2),Count=c(t2),Valid=sum(t2),Probability=c(t2)/sum(t2)),
          "M4F/Table_07_R7_R8_example.csv")
thresholds <- do.call(rbind,lapply(1:15,function(j) {
  y <- counts4(x,ipairs[1,j],ipairs[2,j])
  a <- cutpoints(rowSums(y))
  b <- cutpoints(colSums(y))
  data.frame(Pair=pair_ids[j],First_1=a[1],First_2=a[2],First_3=a[3],Second_1=b[1],Second_2=b[2],Second_3=b[3],
             Binary_first=a[2],Binary_second=b[2])
}))
write_out(thresholds,"M4F/Table_08_pair_thresholds.csv")
pp <- subset(bp,Method=="Polychoric")
stopifnot(identical(pp$Target,co$Pair),max(abs(pp$Estimate-co$Polychoric))<1e-6)
write_out(cbind(co[,1:6],pp[c("Lower_95","Upper_95","Approx_p","Holm")]),"M4F/Table_09_pair_methods.csv")
ii <- match(paste(int$Method,int$Item),paste(bi$Method,bi$Target))
stopifnot(max(abs(int$Difference-bi$Estimate[ii]))<1e-6)
joined <- cbind(int,Boot_low=bi$Lower_95[ii],Boot_high=bi$Upper_95[ii],Boot_Holm=bi$Holm[ii])
write_out(subset(joined,Method=="Polychoric"),"M4F/Table_10_ordinal_integration.csv")
write_out(subset(joined,Method=="Tetrachoric"),"M4F/Table_11_binary_integration.csv")
rates <- t(vapply(split(seq_len(nrow(x)),d$Country),function(i)
    100*colMeans(x[i,]>=3,na.rm=TRUE),numeric(6)))
colnames(rates) <- llm_items
eco <- cor(rates)
matrix_out(eco,"M4F/country_percentage_matrix.csv")
write_out(data.frame(Country=rownames(rates),rates,row.names=NULL),"M4F/country_item_rates.csv")
# Repeat the same random draws as 06a. Record binned counts instead of 120,000 rows.
set.seed(20261221)
picks <- combn(10,5)
hist_data <- list()
for (k in 1:12) {
  j <- match(int$Item[k],llm_items)
  other <- co[[int$Method[k]]][!partner[,j]]
  pool <- colMeans(matrix(other[picks],5))
  samples <- pool[sample.int(length(pool),10000L,replace=TRUE)]
  own <- mean(co[[int$Method[k]]][partner[,j]])
  stopifnot(sum(samples<=own)==int$Hits[k])
  h <- hist(samples,breaks=seq(.35,.85,.005),plot=FALSE)
  hist_data[[k]] <- data.frame(Item=int$Item[k],Method=int$Method[k],Left=head(h$breaks,-1),
                              Right=tail(h$breaks,-1),Draws=h$counts)
}
hh <- do.call(rbind,hist_data)
write_out(hh,"M4F/Figure_08_resampling_bins.csv")
# All chart coordinates below use a common 12 x 8 inch vector canvas.
ink <- "#10344B"; teal <- "#087B75"; rust <- "#A53F18"; muted <- "#426075"
pale <- "#ECF4F4"; edge <- "#C9D9E2"; light <- "#F1F5F7"
num <- function(x) format(x,big.mark=",",trim=TRUE,scientific=FALSE)
tx <- function(x,y,s,size=1,colour=ink,bold=FALSE,adj=.5) text(x,y,s,adj=c(adj,.5),cex=size,col=colour,font=if(bold)2 else 1)
bar <- function(x,y,w,h,fill) rect(x,y,x+w,y+h,col=fill,border=NA)
ln <- function(x,y,x2,y2,col=edge,w=1,lty=1) segments(x,y,x2,y2,col=col,lwd=w,lty=lty)
page <- function(key,title,subtitle) {
  par(mar=rep(0,4),xaxs="i",yaxs="i")
  plot.new();plot.window(c(0,12),c(0,8))
  tx(.42,7.62,key,.84,teal,TRUE,0)
  tx(.42,7.16,title,1.64,ink,TRUE,0)
  tx(.42,6.72,subtitle,1,muted,FALSE,0)
  ln(.42,6.44,11.58,6.44)
}
foot <- function(s,t) {
  ln(.42,.97,11.58,.97)
  tx(.42,.67,s,.96,ink,TRUE,0)
  tx(.42,.31,t,.88,muted,FALSE,0)
}
rowname <- c("Intimate disclosure","Human-like interaction","Feeling less alone","Real-world interaction","Less human contact","Feeling understood")
f3 <- function(v) sprintf("%.3f",v)
palette100 <- colorRampPalette(c("#933919","#F1C6AE","#F8FAFC","#A0D8CF","#075D5A"))(201)
heat <- function(m,l,b,s,title,short=FALSE) {
  tx(l+3*s,b+6*s+.57,title,1.05,teal,TRUE)
  for (j in 1:6) {
    xx <- l+(j-.5)*s
    yy <- b+(6.5-j)*s
    tx(xx,b+6*s+.18,llm_items[j],.85,ink,TRUE)
    tx(l-.11,yy,llm_items[j],.87,ink,TRUE,1)
    for (k in 1:6) {
      v <- m[j,k]
      xc <- l+(k-.5)*s
      bar(xc-s*.49,yy-s*.49,s*.98,s*.98,palette100[101+round(100*v)])
      tx(xc,yy,if(short) sprintf("%.2f",v) else f3(v),if(short) .86 else .96,if(abs(v)>.755)"white" else ink,j==k)
    }
  }
}
legend_strip <- function() {
  for (i in 1:201) bar(3.55+(i-1)*4.9/201,1.31,4.9/201+.001,.09,palette100[i])
  tx(3.40,1.36,"-1",.84,muted,TRUE,1)
  tx(8.58,1.36,"+1",.84,muted,TRUE,0)
  tx(6,1.18,"0",.74,muted)
}
make_rel <- function() {
  pdf(outpath("M4E/reliability_and_dimension.pdf"),width=12,height=8,useDingbats=FALSE,title="Internal consistency and dimensionality")
  on.exit(dev.off())
  page("M4E    /    OBSERVED RESPONSES","Internal consistency and dimensionality",
       sprintf("%s respondents across %d countries answered all six items. Each item contributes once to the total.",num(rel$Complete),rel$Countries))
  for (j in 1:4) {
    l <- .42+2.83*(j-1)
    bar(l,5.49,2.67,.74,pale)
    tx(l+.14,6,c("Raw alpha","Latent omega","Residual RMS","Dimensions retained")[j],.84,teal,TRUE,0)
    tx(l+.14,5.69,c(f3(rel$Raw_alpha),f3(rel$Latent_omega),f3(rel$RMSR),sum(pa$Above_P95))[j],1.33,ink,TRUE,0)
  }
  tx(.44,5.10,"Item diagnostics",1.11,ink,TRUE,0)
  tx(7.52,5.10,"Parallel analysis",1.11,ink,TRUE,0)
  seg <- c(3.08,4.47,5.85)
  tx(seg+.49,4.66,c("Item-rest r","Loading","Alpha if omitted"),.81,muted,TRUE)
  for (j in 1:6) {
    y <- 4.25-(j-1)*.51
    if (j%%2==1) bar(.42,y-.235,6.76,.47,light)
    tx(.50,y,llm_items[j],.90,ink,TRUE,0)
    tx(.97,y,rowname[j],.84,ink,FALSE,0)
    vals <- c(diag_items$Item_rest_r[j],diag_items$Loading[j],diag_items$Alpha_if_removed[j])
    ln(seg,y-.115,seg+.96,y-.115,edge,3)
    ln(seg,y-.115,seg+.96*vals,y-.115,c(teal,teal,rust),3)
    tx(seg+.48,y+.052,f3(vals),.88,ink,TRUE)
  }
  X <- function(x) 7.96+(x-1)*.652
  Y <- function(y) 1.82+y*.60
  for (y in 0:4) {ln(X(1),Y(y),X(6),Y(y));tx(7.79,Y(y),y,.8,muted)}
  for (v in 1:2) {
    yy <- if(v==1) pa$Eigenvalue else pa$Null_P95
    cl <- if(v==1) teal else rust
    lines(X(1:6),Y(yy),col=cl,lwd=2.2,lty=v)
    points(X(1:6),Y(yy),pch=if(v==1)16 else 17,col=cl,cex=.90)
  }
  tx(X(1:6),1.60,1:6,.8,muted)
  tx(9.59,1.26,"Eigenvalue rank",.82,muted)
  tx(c(8.37,10.48),4.66,c("Observed","95th percentile"),.85,c(teal,rust),TRUE)
  tx(8.37,Y(pa$Eigenvalue[1])-.07,f3(pa$Eigenvalue[1]),.85,teal,TRUE,0)
  foot(sprintf("No omission raised alpha. Only the first eigenvalue exceeded its benchmark in %d independent item permutations.",pa$Permutations[1]),
       "Omega applies to underlying continuous responses. A one-factor exploratory fit alone cannot establish cross-country equivalence.")
}
make_rel()
make_figures <- function() {
  pdf(outpath("M4F/association_figures.pdf"),width=12,height=8,useDingbats=FALSE,title="Response distributions and associations")
  on.exit(dev.off())
  page("FIGURE 3    /    RESPONSE DISTRIBUTIONS","Human-like interaction and feeling understood",
    "Each item uses its own valid respondents. Numbers beside the bars show the percentage and count in each category.")
  for (k in 1:2) {
    id <- c("R8","R12")[k]
    sub <- subset(marg,Item==id)
    l <- .5+(k-1)*5.75
    tx(l,5.95,sprintf("%s   /   %s ratings",id,num(sub$Valid[1])),1.10,ink,TRUE,0)
    for (j in 1:4) {
      y <- 5.23-(j-1)*1.07
      cl <- if(j<=2) muted else teal
      tx(l,y,labels[j],.95,cl,TRUE,0)
      tx(l+5.00,y,sprintf("%.2f%%    (%s)",sub$Percent[j],num(sub$Count[j])),.95,cl,TRUE,1)
      bar(l,y-.46,5,.26,light)
      bar(l,y-.46,5*sub$Percent[j]/50,.26,cl)
    }
    tx(l,1.27,"0%",.78,muted,FALSE,0)
    tx(l+5,1.27,"50%",.78,muted,FALSE,1)
  }
  foot(sprintf("Agreement reached %.2f%% for R8 and %.2f%% for R12.",100*mean(x[,"R8"]>=3,na.rm=TRUE),100*mean(x[,"R12"]>=3,na.rm=TRUE)),
       "Both agreement categories count as endorsement. Each percentage excludes missing responses to that item.")
  page("FIGURE 4    /    PAIRED RESPONSES","How often did the same people agree with both items?",
       sprintf("R8 is shown in rows and R12 in columns. Each cell uses the same %s respondents with two valid ratings.",num(sum(t4))))
  counts <- addmargins(t4)
  pc <- 100*counts/sum(t4)
  pal <- colorRampPalette(c("#EDF6F5","#76C7BB","#075D5A"))(101)
  for (j in 1:5) {
    y <- 5.22-(j-1)*.88
    lab <- c(labels,"Total")[j]
    tx(2.58,y,lab,.91,ink,TRUE,1)
    tx(3.61+(j-1)*1.75,5.99,lab,.83,ink,TRUE)
    for(k in 1:5) {
      xc <- 3.61+(k-1)*1.75
      margin <- j==5 || k==5
      w <- pc[j,k]/max(pc[1:4,1:4])
      fill <- if(margin) light else pal[1+round(w*100)]
      col <- if(!margin && w>.72) "white" else ink
      bar(xc-.857,y-.42,1.714,.84,fill)
      tx(xc,y+.115,sprintf("%.2f%%",pc[j,k]),1.03,col,TRUE)
      tx(xc,y-.148,num(counts[j,k]),.86,col)
    }
  }
  foot(sprintf("%s participants agreed with both statements (%.2f%% of paired responses).",num(sum(t4[3:4,3:4])),sum(pc[3:4,3:4])),
       "The interior cells sum to 100% before rounding. Paired marginals may differ from the single-item percentages in Figure 3.")
  page("FIGURES 5 AND 7    /    CORRELATION MATRICES","Binary and four-category associations",
       sprintf("Each cell uses respondents who answered both items. Sample sizes range from %s to %s.",num(min(co$Valid)),num(max(co$Valid))))
  heat(mm$Tetrachoric,1.28,1.65,.653,"5    Tetrachoric   /   binary")
  heat(mm$Polychoric,7.10,1.65,.653,"7    Polychoric   /   four categories")
  legend_strip()
  foot(sprintf("The strongest pair in both matrices was R8 and R12 (%.3f binary, %.3f ordinal).",mm$Tetrachoric[2,6],mm$Polychoric[2,6]),
       "The common colour scale runs from -1 to +1. Figure 6 is provided separately as the circular plot in item_associations.pdf.")
  page("TABLE 9    /    CORRELATION METHODS","All 15 pairs on matched response sets",
       "The interval and Holm-adjusted test refer to the polychoric estimate. The other methods use the same paired respondents.")
  cn <- c(.56,2.38,3.96,5.52,6.79,8.14,10.12,11.40)
  bar(.42,5.94,11.16,.42,pale)
  tx(cn[1],6.15,"Pair",.9,ink,TRUE,0)
  tx(cn[-1],6.15,c("Valid n","Polychoric","Tetrachoric","Pearson","Spearman","95% interval","Holm p"),.87,ink,TRUE,1)
  for(i in 1:15) {
    y <- 5.765-(i-1)*.315
    focal <- co$Pair[i]=="R9_R12"
    if(i%%2==0 || focal) bar(.42,y-.15,11.16,.30,if(focal)"#FCEBDD" else light)
    tx(.56,y,gsub("_"," / ",co$Pair[i]),.88,if(focal) rust else ink,TRUE,0)
    vals <- c(num(co$Valid[i]),f3(as.numeric(co[i,3:6])),sprintf("[%.3f, %.3f]",pp$Lower_95[i],pp$Upper_95[i]),
              if(pp$Holm[i]<.001)"<0.001" else f3(pp$Holm[i]))
    tx(cn[-1],y,vals,.88,if(focal)rust else ink,focal,1)
  }
  foot("R9 and R12 are highlighted for review. A separate forest plot shows how their relationship varies across countries.",
       "The 95% intervals use 999 whole-country bootstrap draws. The approximate two-sided tests use 49 degrees of freedom.")
  page("FIGURE 8    /    RELATIVE INTEGRATION","R11 had weaker links with the other five items",
       "Each histogram shows the means of five randomly selected correlations from the ten pairs that exclude R11.")
  for(k in 1:2) {
    m <- c("Polychoric","Tetrachoric")[k]
    h <- subset(hh,Item=="R11" & Method==m)
    r <- subset(int,Item=="R11" & Method==m)
    l <- .86+(k-1)*5.72
    X <- function(v) l+(v-.55)*32
    Y <- function(v) 1.92+v*3.1/(ceiling(max(h$Draws)/500)*500)
    tx(l,5.99,m,1.13,ink,TRUE,0)
    tx(l,5.59,sprintf("Observed %.3f     Comparison %.3f     Gap %+.3f",r$Mean_5,r$Mean_10,r$Difference),.88,muted,FALSE,0)
    for(t in seq(0,ceiling(max(h$Draws)/500)*500,500)) {
      ln(X(.55),Y(t),X(.70),Y(t))
      tx(X(.55)-.09,Y(t),t,.72,muted,FALSE,1)
    }
    good <- h$Draws>0
    rect(X(h$Left[good])+.003,Y(0),X(h$Right[good])-.003,Y(h$Draws[good]),col=teal,border=NA)
    ln(X(r$Mean_5),Y(0),X(r$Mean_5),5.08,rust,2.2,2)
    tx(X(r$Mean_5)+.10,4.82,"R11",.84,rust,TRUE,0)
    at <- seq(.55,.70,.03)
    tx(X(at),1.67,sprintf("%.2f",at),.78,muted)
    tx(l+2.4,1.29,"Mean correlation",.83,ink,TRUE)
  }
  foot("The dashed lines show the R11 means. None of the 10,000 draws fell at or below the observed mean for either method.",
       "The vertical axis counts draws in bins of width 0.005. All 252 distinct subsets were also checked. The comparisons are exploratory.")
  page("TABLES 10 AND 11    /    RELATIVE INTEGRATION","How closely does each item relate to the others?",
       "Each point compares the five correlations involving that item with the ten that exclude it. Bars show 95% country bootstrap intervals.")
  for(j in 1:6) {
    y <- 5.23-(j-1)*.61
    if (j%%2==1) bar(.42,y-.29,11.16,.58,light)
    tx(.50,y,llm_items[j],.94,ink,TRUE,0)
    tx(.97,y,rowname[j],.88,ink,FALSE,0)
  }
  for(k in 1:2) {
    m <- c("Polychoric","Tetrachoric")[k]
    a <- subset(joined,Method==m)
    stopifnot(identical(a$Item,llm_items))
    l <- 3.09+(k-1)*4.38
    X <- function(v) l+(v+.10)*14
    tx(l+1.40,5.99,m,1.06,teal,TRUE)
    tx(l+3.77,5.99,"Difference",.90,muted,TRUE,1)
    at <- seq(-.10,.10,.05)
    ln(X(at),1.86,X(at),5.57,c(edge,edge,muted,edge,edge),1.2)
    tx(X(at),1.60,sprintf("%.2f",at),.78,muted)
    cl <- ifelse(a$Difference<0,rust,teal)
    y <- 5.23-(0:5)*.61
    ln(X(a$Boot_low),y,X(a$Boot_high),y,cl,3)
    points(X(a$Difference),y,col=cl,pch=16,cex=1.1)
    tx(l+3.77,y,sprintf("%+.3f",a$Difference),.96,cl,TRUE,1)
    tx(l+1.4,1.27,"Mean of five minus mean of ten",.80,muted)
  }
  foot("R11 had the weakest average links in both analyses. R12 had the strongest.",
       "Intervals reflect resampling 50 countries together with their respondents. Item retention also depends on the content of each question.")
  page("FIGURE 9    /    COUNTRY AND INDIVIDUAL ASSOCIATIONS","Country percentages answer a different question",
       "The left matrix compares endorsement rates between 50 countries. The right compares four-category ratings between people.")
  heat(eco,1.28,1.65,.653,"Countries   /   Pearson")
  heat(mm$Pearson,7.10,1.65,.653,"Individuals   /   Pearson")
  legend_strip()
  foot(sprintf("R9 and R12 correlated %.3f across country percentages and %.3f across paired individual ratings.",eco[3,6],mm$Pearson[3,6]),
       "The country-level value describes aggregate rates. It cannot be used to infer the strength of an individual association.")
}
make_figures()
