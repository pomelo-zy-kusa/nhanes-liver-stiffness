# Run from rcheck/. No Python code or intermediate microdata are used.
suppressPackageStartupMessages(library(survey))
options(survey.lonely.psu="fail")
run <- function(year,cut) {
  pre <- year==2017
  getx <- function(k) {
    nm <- if(pre) paste0("P_",k) else paste0(k,"_L")
    x <- foreign::read.xport(paste0("../data/",nm,".xpt"))
    stopifnot(!anyDuplicated(x$SEQN))
    x
  }
  d <- getx("DEMO")
  d$wt <- if(pre) d$WTMECPRP else d$WTMEC2YR
  d <- subset(d,RIDSTATR==2 & wt>0)
  l <- getx("LUX")
  l <- l[match(d$SEQN,l$SEQN),]
  b <- getx("BMX")
  bmi <- b$BMXBMI[match(d$SEQN,b$SEQN)]
  adult <- d$RIDAGEYR>=18
  E <- adult & l$LUAXSTAT %in% 1:2 & !is.na(l$LUXSMED)
  C <- E & l$LUAXSTAT==1
  P <- E & !C
  reason <- l$LUARXNC
  tech <- P & reason %in% 2:3
  few <- l$LUANMVGP<10
  high <- !is.na(l$LUXSIQRM) & l$LUXSIQRM>=30
  probe <- trimws(l$LUAPNME)
  known <- !is.na(bmi)
  stopifnot(all(probe[E] %in% c("M","XL")),all(reason[P] %in% 1:3),
    all(c(sum(adult),sum(C),sum(E),sum(E & !known))==
      if(pre) c(8965,7768,8318,81) else c(6337,5526,5874,40)))
  y <- !is.na(l$LUXSMED) & l$LUXSMED>=cut
  cols <- list()
  expr <- list()
  add <- function(k,a) {
    stopifnot(!anyNA(a))
    cols[[paste0(k,"N")]] <<- as.numeric(a)
    cols[[paste0(k,"Y")]] <<- as.numeric(a & y)
    paste0("(",k,"Y/",k,"N)")
  }
  put <- function(k,v) {
    expr[[k]] <<- paste0("(",v,")")
    expr[[k]]
  }
  diff2 <- function(a,b) paste0("(",a,"-",b,")")
  domain <- function(label,mask) {
    k <- paste0("g",length(cols))
    a <- put(paste0(label,"_complete"),add(paste0(k,"c"),C & mask))
    b <- put(paste0(label,"_expanded"),add(paste0(k,"e"),E & mask))
    put(paste0(label,"_change"),diff2(b,a))
  }
  domain("all",TRUE)
  component <- function(k,a) {
    add(k,a)
    paste0("((",k,"Y-",k,"N*g0cY/g0cN)/g0eN)")
  }
  f <- put("short_fast_component",component("fast",P & reason==1))
  t1 <- put("technical_component",component("tech",tech))
  put("technical_minus_fast",diff2(t1,f))
  for (rule in c("coded","count_first","variability_first")) {
    lo <- switch(rule,coded=reason==2,count_first=few,variability_first=!high)
    labels <- if(rule=="coded") c("few_valid_component","high_variability_component","high_minus_few") else paste0(rule,c("_count","_variability","_difference"))
    u <- put(labels[1],component(paste0(rule,"l"),tech & lo))
    v <- put(labels[2],component(paste0(rule,"h"),tech & !lo))
    put(labels[3],diff2(v,u))
  }
  share <- function(k,mask) {
    add(k,E & mask)
    add(paste0(k,"x"),E & mask & probe=="XL")
    paste0("(",k,"xN/",k,"N)")
  }
  mix <- put("pooled_XL_share",share("pool",known))
  for (p in c("either","M","XL")) {
    a <- if(p=="either") TRUE else probe %in% p
    if(p!="either") domain(p,a)
    h <- domain(paste0(p,"_high"),a & known & bmi>=30)
    s <- domain(paste0(p,"_low"),a & known & bmi<30)
    put(paste0("BMI_contrast_",p),diff2(h,s))
  }
  for(i in 0:1) {
    put(paste0("XL_share_group_",i),share(paste0("grp",i),known & (bmi>=30)==i))
    group <- ifelse(known,bmi>=30,i)
    h <- domain(paste0("assign_missing_",i,"_group_1"),group==1)
    s <- domain(paste0("assign_missing_",i,"_group_0"),group==0)
    put(paste0("BMI_contrast_missing_to_",i),diff2(h,s))
  }
  mixfun <- function(x) paste0("(1-",x,")*",expr$BMI_contrast_M,"+",x,"*",expr$BMI_contrast_XL)
  put("BMI_contrast_fixed25",mixfun("0.25"))
  std <- put("BMI_contrast_common_mix",mixfun(mix))
  put("crude_minus_common_mix",diff2(expr$BMI_contrast_either,std))
  design <- svydesign(~SDMVPSU,strata=~SDMVSTRA,weights=~wt,data=d,nest=TRUE)
  df <- degf(design)
  totals <- svytotal(as.matrix(as.data.frame(cols)),design)
  do.call(rbind,lapply(names(expr),function(k) {
    q <- svycontrast(totals,parse(text=paste0("100*",expr[[k]]))[[1]])
    est <- as.numeric(coef(q))
    se <- sqrt(vcov(q)[1,1])
    crit <- qt(1-0.025/ifelse(k=="technical_minus_fast",4,1),df)
    data.frame(cycle=year,cutoff=cut,metric=k,estimate=est,se=se,low95=est-crit*se,high95=est+crit*se,df=df,row.names=NULL)
  }))
}
res <- do.call(rbind,lapply(c(2017,2021),function(y) rbind(run(y,8),run(y,12))))
write.csv(res,"R_results.csv",row.names=FALSE)
ref <- read.csv("../checks/verification.csv")
extra <- subset(ref,select=c(year,kPa,contrast,point,Taylor_SE,Taylor_low,Taylor_high,df))
names(extra) <- names(res)
compare <- function(a,src) {
  key <- names(res)[1:3]
  m <- merge(a,res,by=key,suffixes=c(".ref",".R"))
  stopifnot(!anyDuplicated(a[key]),nrow(m)==nrow(a),all(m$df.ref==m$df.R))
  out <- m[key]
  out$source <- src
  for(k in names(res)[4:7]) out[[k]] <- abs(m[[paste0(k,".ref")]]-m[[paste0(k,".R")]])
  out
}
err <- rbind(compare(read.csv("../analysis/estimates.csv"),"estimates"),compare(read.csv("../analysis/effects.csv"),"effects"),compare(extra,"verification"))
write.csv(err,"absolute_errors.csv",row.names=FALSE)
print(aggregate(err[5:8],list(err$source),max))
print(head(subset(err,apply(err[5:8],1,max)>1e-6)))
stopifnot(nrow(res)==248,nrow(err)==288,nrow(unique(err[1:3]))==nrow(res),max(err[5:8])<=1e-6)
writeLines(grep("^(BLAS|LAPACK):",capture.output(sessionInfo()),invert=TRUE,value=TRUE),"session.txt")
cat(nrow(res),"unique results,",nrow(err),"reference comparisons passed\n")
