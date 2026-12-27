# Independent reconstruction of engineered losses and all plate-level summaries.
# R >= 4.6 with tools::sha256sum, survival. Inputs are two unmodified public CSVs.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==3L)
suppressPackageStartupMessages(library(survival))
options(stringsAsFactors=FALSE)
invisible(Sys.setlocale("LC_COLLATE","C"))
read_raw <- function(path,hash) {
    stopifnot(unname(tools::sha256sum(path))==hash)
    read.csv(path,check.names=FALSE,colClasses="character",na.strings=character(0))
}
alm <- read_raw(args[1],"434498be99c454f2aaee9cd17448af0faa3affa515762f69f7e9b03e50c9731f")
nat <- read_raw(args[2],"7029ba7ddbd9ccc48b1c777c8000d02b8232aeeb77cd13dae2c3452fa7c0575b")
out <- read.csv(args[3],colClasses="character",na.strings=character(0))
asNum <- function(t) {
  s <- as.numeric(strsplit(t,"/",fixed=TRUE)[[1]])
  if (length(s)==1L) return(s)
  stopifnot(length(s)==2L,s[2]>0)
  s[1]/s[2]
}
for (key in c("death_id","plate_id","observation_id","experiment_id"))
  stopifnot(!length(intersect(nat[[key]],alm[[key]])))
stopifnot(nrow(nat)==26333L,nrow(alm)==8846L,nrow(out)==202L,!anyDuplicated(nat$death_id))
stopifnot(all(alm$ObsReason[alm$Censor=="1"]=="1 lost, 0 bag, 0 ext."))
stopifnot(length(unique(nat$plate_id))==740L)
err <- c(mean=0,variance=0,known=0,first=0,complete=0,maximum=0)
check <- function(study,plate,age,isdead,expected_age=NULL) {
    f=survfit(Surv(age,isdead)~1,timefix=FALSE)
    z=summary(f,rmean=max(age))$table
    m=z[["rmean"]]; v=z[["se(rmean)"]]^2
    n=length(age); c0=sum(isdead==0)
    # Every benchmark is strictly in the first branch.
    stopifnot(c0>0,n>c0,v<(1/c0-1/n)*m^2)
    bound=m+sqrt(n*(n-c0)*v/c0)
    first=min(age[isdead==0])
    for(h in c(30,60)) {
        row=out[out$plate==plate & out$study==study & out$h==h,]
        stopifnot(nrow(row)==1L,n==row$n,c0==row$c)
        knownlo=mean(pmin(age,h)); knownhi=mean(ifelse(isdead==0,h,pmin(age,h)))
        reportlo=asNum(row$left_a)-sqrt(asNum(row$left_b))
        reporthi=asNum(row$right_a)-sqrt(asNum(row$right_b))
        stopifnot(reportlo<=knownlo+1e-11,reporthi>=knownhi-1e-11,
           first<=bound+1e-11,(bound>=h)==as.logical(as.integer(row$can_reach)),
           (first>=h)==as.logical(as.integer(row$reached)),row$max_Q_closed=="1")
        truth_error=0
        if (!is.null(expected_age)) {
            actual=mean(pmin(expected_age,h))
            truth_error=abs(actual-asNum(row$truth))
            stopifnot(actual>=reportlo-1e-11,actual<=reporthi+1e-11)
        }
        err <<- pmax(err,c(abs(m-asNum(row$m)),abs(v-asNum(row$v)),
                      abs(knownlo-asNum(row$dates_low)),abs(first-asNum(row$first_loss)),
                      max(abs(knownhi-asNum(row$dates_high)),truth_error),abs(bound-asNum(row$max_Q))))
    }
}
n1=0L;n2=0L;n3=0L
for (s in split(alm,alm$plate_id)) {
    if(!any(s$Censor=="1"))next
    n1=n1+1L
    check("ALM",s$plate_id[1],as.numeric(s$DeathAge),as.numeric(s$Dead))
}
for (x in split(nat,nat$plate_id)) {
    if (nrow(x)<3L || any(x$Censor!="0") || any(x$Dead!="1")) next
    age=as.numeric(x$DeathAge)
    stopifnot(all(is.finite(age)),min(age)>=0)
    ok=which(age>10)
    if(!length(ok))next
    d=vapply(x$death_id[ok],function(id) tools::sha256sum(bytes=charToRaw(paste0("km-readout-2026|",id))),"")
    who=ok[order(d,x$death_id[ok],method="radix")[1]]
    true_age=age
    stopifnot(true_age[who]>10)
    age[who]=10
    status=as.integer(seq_along(age)!=who)
    n2=n2+1L;n3=n3+nrow(x)
    check("Manual",x$plate_id[1],age,status,true_age)
}
stopifnot(n1==12,n2==89,n3==3143,all(err[1:5]<1e-11),err[6]<5.1e-9)
cat(sprintf("PASS R %s, survival %s. Flags on %d ALM plates, %d held plates, %d complete rows. Recreated 178 known means and 202 report pairs.\n",getRversion(),packageVersion("survival"),n1,n2,n3))
print(err,digits=8)

# Post hoc sensitivity. Calendar fields were not inputs to the inverse calculation.
missing=is.na(as.Date(alm$StartDate,format="%Y-%m-%d"))
stopifnot(all(missing==is.na(as.Date(alm$ObsDate,format="%Y-%m-%d"))),
          sum(missing)==495L,length(unique(alm$plate_id[missing]))==16L,
          sum(alm$Censor[missing]=="1")==3L)
observed_days=function(x) as.numeric(as.Date(x$ObsDate)-as.Date(x$StartDate))
stopifnot(all(observed_days(nat)==as.numeric(nat$DeathAge)),
          all(observed_days(alm[!missing,])==floor(as.numeric(alm$DeathAge[!missing]))))
s=out[out$study=="ALM" & !out$plate %in% alm$plate_id[missing],]
q=function(z) vapply(z,asNum,numeric(1),USE.NAMES=FALSE)
m=q(s$m);v=q(s$v);h=q(s$h);n=q(s$n);c0=q(s$c)
sharp=q(s$right_a)-sqrt(q(s$right_b))-q(s$left_a)+sqrt(q(s$left_b))
cost=sapply(seq_along(n),function(i) {
    d=n[i]-c0[i];k=0:d
    min(k*h[i]+pmax(0,(d-k)*m[i]-sqrt(n[i]*v[i]*(d-k)*(k+c0[i]))))/n[i]
})
coarse=pmin(m,h)*(1-c0/n)+h*c0/n-cost
summ=cbind(Count=tapply(coarse,h,mean),Sharp=tapply(sharp,h,mean))
stopifnot(nrow(s)==20L, all(abs(summ-matrix(c(2.890269,3.933699,2.492897,2.813166),nrow=2))<1e-6))
cat("PASS calendar sensitivity, 10 flagged plates with both dates\n")
print(summ,digits=8)
