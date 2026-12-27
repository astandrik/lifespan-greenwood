# Independent check from the source CSV via survival::survfit.
# Run: Rscript --vanilla independent.R ALM_NP1_PG_RVL.csv plates.csv
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==2)
suppressPackageStartupMessages(library(survival))
raw <- read.csv(args[[1]],check.names=FALSE,stringsAsFactors=FALSE)
res <- read.csv(args[[2]],colClasses="character")
stopifnot(nrow(raw)==8846L, length(unique(raw$plate_id))==292L, nrow(res)==584L,
          !anyDuplicated(raw$death_id), all(raw$Dead+raw$Censor==1), sum(raw$Censor)==15L)
asNum <- function(t) {
    v<-as.numeric(strsplit(t,"/",fixed=TRUE)[[1]])
    if(length(v)==1) return(v)
    stopifnot(length(v)==2, v[2]>0)
    v[1]/v[2]
}
err <- c(mean=0,variance=0,rawlo=0,rawhi=0)
ns<-0L
for (p in sort(unique(raw$plate_id))) {
    d <- raw[raw$plate_id==p,]
    u <- d$DeathAge
    z <- survfit(Surv(DeathAge,Dead) ~ 1, data=d, timefix=FALSE)
    out <- summary(z,rmean=max(u))$table
    stopifnot(out['records']==length(u),out['events']==sum(d$Dead))
    m <- unname(out["rmean"])
    v <- unname(out["se(rmean)"])^2
    for (h in c(30,60)) {
        s<-res[res$plate==as.character(p) & res$h==as.character(h),]
        stopifnot(nrow(s)==1,as.numeric(s$n)==length(u),as.numeric(s$c)==sum(d$Censor))
        a <- mean(pmin(u,h))
        b <- mean(ifelse(d$Dead==1,pmin(u,h),h))
        cmp<-c(m-asNum(s$mu),v-asNum(s$greenwood_variance),a-asNum(s$data_lower_exact),b-asNum(s$data_upper_exact))
        err<-pmax(err,abs(cmp))
        stopifnot(all(is.finite(cmp)),max(abs(cmp))<1e-8,
                  a>=as.numeric(s$infimum)-1e-8,b<=as.numeric(s$supremum)+1e-8)
        ns<-ns+1L
    }
}
stopifnot(ns==584L,max(err[c('mean','variance')])<3e-14)
cat(sprintf("PASS survival %s, R %s, 292 plates, %d horizon checks, max differences\n",packageVersion("survival"),getRversion(),ns))
print(err,digits=8)
