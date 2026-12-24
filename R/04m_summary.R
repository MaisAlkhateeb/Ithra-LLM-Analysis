model_figure <- function(tab,score,path) {
  pdf(path,width=11.7,height=8.3,useDingbats=FALSE,title="Ithra | Two definitions of agreement")
  on.exit(dev.off(),add=TRUE)
  par(mar=rep(0,4),xaxs="i",yaxs="i",family="Helvetica")
  plot.new()
  plot.window(xlim=c(0,100),ylim=c(0,100))
  ink <- "#12354B"
  teal <- "#026960"
  dim <- "#445F71"
  txt <- function(x,y,s,cex=1,col=ink,bold=FALSE,adj=0)
    text(x,y,s,cex=cex,col=col,font=if(bold) 2 else 1,adj=c(adj,.5))
  txt(4,95,"ITHRA    /    RELATIONAL AI USE                                           50 COUNTRIES     /     AGES 18-84",.92,teal,TRUE)
  txt(4,88.5,"Agreement by item and across the six items",1.95,ink,TRUE)
  txt(4,82.7,"Both models use the same 32,787 AI users. Each country contributes equally to the percentages below.",1.08,dim)
  rect(38,75,66.5,79.5,col=ink,border=NA)
  rect(67,75,96,79.5,col=teal,border=NA)
  txt(52.25,77.3,"Somewhat or strongly agree",.9,"white",TRUE,.5)
  txt(81.5,77.3,"Strongly agree only",.9,"white",TRUE,.5)
  xx <- c(42.9,53,62.4,72,82.3,91.8)
  txt(4,72,"Outcome",.94,dim,TRUE)
  txt(36.7,72,"Valid n",.94,dim,TRUE,1)
  txt(xx,72,rep(c("Unweighted","Weighted","Diff. (pp)"),2),.8,dim,TRUE,.5)
  txt(4,66.8,"MODEL 1     /     Each item separately",.98,teal,TRUE)
  txt(4,28.8,"MODEL 2     /     Endorsement on at least four items",.98,teal,TRUE)
  lab <- c("R7    Share intimate details","R8    Interact as with a person","R9    Feel less alone",
           "R10  Improve real-world contact","R11  Need less human contact","R12  Feel understood","At least four of six")
  for (k in 1:7) {
    y <- c(seq(61.5,34.5,length.out=6),23.1)[k]
    if(k%%2==1) rect(3.5,y-2.6,96,y+2.6,col=if(k==7) "#D9EFEA" else "#EFF4F8",border=NA)
    txt(4,y,lab[k],.95,ink,k==7)
    txt(36.7,y,format(tab$N[k],big.mark=","),.94,ink,k==7,1)
    v <- unlist(tab[k,c("Agree_unweighted_pct","Agree_weighted_pct","Agree_difference_pp",
                        "Strong_unweighted_pct","Strong_weighted_pct","Strong_difference_pp")])
    txt(xx,y,ifelse(seq_along(v)%%3==0,sprintf("%+.2f",v),sprintf("%.2f%%",v)),.94,ink,k==7,.5)
  }
  txt(4,16.2,sprintf("Mean rating on the 1-4 scale     %.3f unweighted     /     %.3f weighted",score$Unweighted,score$Weighted),1.03,ink,TRUE)
  txt(4,11.5,"Model 1 uses each item's valid answers. Model 2 counts 'Don't know' as no endorsement. Strong agreement is a subset of agreement.",.89,dim)
  txt(4,7.9,"Weights apply within countries. Differences are weighted minus unweighted in percentage points (pp), calculated before rounding.",.89,dim)
  txt(4,4.3,"The four-item rule is a descriptive measure. It has no established diagnostic interpretation.",.89,dim)
}
