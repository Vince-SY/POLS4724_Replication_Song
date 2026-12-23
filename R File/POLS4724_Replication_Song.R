# Yaowensong Song | POLS GU 4724 | Replication Report
# Chen, Pan & Xu (2016), AJPS 60(2), 383-400. DOI 10.1111/ajps.12207
# Run Rscript --vanilla CPX_Edited.R with forum.dta beside this file.
# For interactive use, open this folder as the working directory and source the script.
# Only foreign (recommended with R) and standard R packages are needed.
# T0 baseline, T1 collective action, T2 report to superiors, T3 CCP membership.
# All estimates are in probability units unless suffixed _pp.
args <- grep("^--file=", commandArgs(FALSE), value=TRUE)
if (!interactive() && length(args) && basename(args[1]) != "--file=-") {
  script <- sub("^--file=", "", args[1])
  if (file.exists(script)) setwd(dirname(normalizePath(script)))
}
if (!file.exists("forum.dta")) stop("Set the working directory to the folder containing forum.dta.")
# 1. Sample and assignment ----------------------------------------------------
dir.create("results",showWarnings=FALSE)
d <- foreign::read.dta("forum.dta", convert.factors=FALSE)
stopifnot(nrow(d)==2869, sum(d$posted)==2103, all(d$response_public<=d$response),
          all(d$treat==d$tr1+2*d$tr2+3*d$tr3),
          !anyNA(d$city), length(unique(d$city))==340)
d$private <- d$response-d$response_public
save_table <- function(x,name) write.csv(x,paste0("results/",name,".csv"),row.names=FALSE)
counts <- aggregate(cbind(n=rep(1,nrow(d)),posted,response,response_public,private)~treat,d,sum)
counts$public_share <- with(counts,response_public/response)
save_table(counts,"counts")

# 2. Balance ----------------------------------------------------------------
# Table 1. Omnibus F tests for equality across the four arms.
published <- c(.84,.85,.85,.44,.49,.85,.63,.54,.79,.99,.78,.54,.48,.36,.44,.77,.99,.98,.97,1,.96,1,.96,.96,.93,.98,.91)
bal <- do.call(rbind,lapply(names(d)[22:48],function(x){
 m <- lm(reformulate("factor(treat)",x),d)
 X <- model.matrix(m)
 A <- solve(crossprod(X))
 V <- A%*%crossprod(X*resid(m))%*%A*nobs(m)/df.residual(m)
 b <- coef(m)[-1]
 f <- c(drop(crossprod(b,solve(V[-1,-1],b)))/3,3,df.residual(m))
 a <- tapply(d[[x]],d$treat,mean,na.rm=TRUE)
 data.frame(variable=x,N=nobs(m),control=a[1],T1=a[2],T2=a[3],T3=a[4],
            F=unname(f[1]),p=pf(f[1],f[2],f[3],lower.tail=FALSE),row.names=NULL)
}))
bal$published_p <- published
save_table(bal,"balance")

# 3. Treatment effects ------------------------------------------------------
ys <- c("response","response_public","direct")
# Printed benchmarks are used only to check estimates calculated from the data.
# Table 2 columns 1,4 and Table 3 columns 1,3. HC1 sandwich.
fit <- function(y,s,col,b,se) {
  m <- lm(reformulate(c("tr1","tr2","tr3"),y),data=s)
  X <- model.matrix(m)
  A <- solve(crossprod(X))
  V <- A %*% crossprod(X*resid(m)) %*% A * nrow(X)/df.residual(m)
  data.frame(source=col,n=nobs(m),term=names(coef(m)),estimate=unname(coef(m)),
             HC1=unname(sqrt(diag(V))),published=b,published_SE=se)
}
p <- subset(d,posted==1)
models <- rbind(
 fit("response",d,"2.1",c(.232,.077,.068,.033),c(.016,.023,.023,.023)),
 fit("response",p,"2.4",c(.320,.101,.083,.040),c(.020,.030,.030,.029)),
 fit("response_public",d,"3.1",c(.153,.079,.038,.032),c(.013,.021,.020,.020)),
 fit("response_public",p,"3.3",c(.212,.106,.046,.040),c(.018,.027,.026,.026)))
models$gap <- models$estimate-models$published
save_table(models,"replication")

# FWL absorption of city indicators. HC1 uses full model rank.
estimate <- function(s,y,x,terms){
 X <- model.matrix(x,s)[,-1,drop=FALSE]
 Z <- cbind(s[[y]],X)
 g <- factor(s$city)
 Z <- Z-(rowsum(Z,g)/as.numeric(table(g)))[as.integer(g),,drop=FALSE]
 X <- Z[,-1,drop=FALSE]
 m <- lm.fit(X,Z[,1])
 stopifnot(m$rank==ncol(X))
 df <- nrow(X)-nlevels(g)-m$rank
 A <- solve(crossprod(X))
 V <- A%*%crossprod(X*m$residuals)%*%A*nrow(X)/df
 L <- diag(ncol(X));colnames(L) <- rownames(L) <- colnames(X)
 L <- L[terms,,drop=FALSE]
 L <- rbind(L,contrast=L[1,]-L[2,])
 b <- drop(L%*%m$coefficients); se <- sqrt(diag(L%*%V%*%t(L)))
 data.frame(y,term=rownames(L),N=nrow(X),b,se,p=2*pt(-abs(b/se),df),
            lower=b-qt(.975,df)*se,upper=b+qt(.975,df)*se,row.names=NULL)
}
tr <- c("tr1","tr2","tr3")
dem <- c("logpop","nonagrhh","urban","eduyr","unemploy","minor")
web <- c("forum_response","forum_recent_response","forum_imme_viewable","post_email","post_name","post_idnum","post_tel","post_address")
adjust <- function(s,y,v,id){
 for(j in v) s[[j]] <- s[[j]]-mean(d[[j]],na.rm=TRUE)
 f <- if(length(v)) as.formula(paste("~(tr1+tr2+tr3)*(",paste(v,collapse="+"),")")) else reformulate(tr)
 data.frame(id,estimate(s,y,f,tr))
}
adj <- rbind(adjust(d,"response",NULL,"2.2"),adjust(d,"response",dem,"2.3"),
 adjust(p,"response",NULL,"2.5"),adjust(p,"response",c(dem,web),"2.6"),
 adjust(d,"response_public",dem,"3.2"),adjust(p,"response_public",c(dem,web),"3.4"))

# Published treatment coefficients and HC1 SEs in adjusted columns.
keep <- adj$term!="contrast"
adj$published <- adj$published_se <- NA_real_
adj$published[keep] <- c(65,61,25,66,61,26,90,94,30,100,92,40,77,38,32,105,63,47)/1000
adj$published_se[keep] <- c(21,22,21,22,22,21,29,29,29,29,29,28,20,19,19,27,26,27)/1000
save_table(adj,"adjusted")
stopifnot(all(round(bal$p,2)==published),all(abs(models$gap)<.0005),
 all(abs(models$HC1-models$published_SE)<.0005),
 all(abs(adj$b[keep]-adj$published[keep])<.0005),
 all(abs(adj$se[keep]-adj$published_se[keep])<.0005))

# Table 4. All assigned counties, including nonresponses.
content <- table(d$treat,d$response_content)
colnames(content) <- c("silent","deferral","referral","direct")
save_table(data.frame(arm=0:3,content=I(as.matrix(unclass(content)))),"content")
d$direct <- as.integer(d$response_content==3)

# Figures 3 and 5. Use arm-specific intervals for levels and HC1 for differences.
labels <- c("Baseline","Collective action","Report to superiors","Party membership")
fig <- do.call(rbind,lapply(ys[1:2],function(y){
 a <- split(p[[y]],p$treat)
 data.frame(outcome=y,arm=labels,rate=sapply(a,mean),
  se=sapply(a,function(v)sqrt(mean(v)*(1-mean(v))/length(v))*sqrt(nrow(p)/(nrow(p)-4))))
}))
save_table(fig,"posted_rates")
pdf("posted.pdf",width=8,height=2.45,useDingbats=FALSE)
par(mfrow=c(1,2),mar=c(3.3,8,2,1),mgp=c(1.8,.5,0),las=1)
for(y in ys[1:2]){
 a <- subset(fig,outcome==y)
 plot(100*a$rate,4:1,xlim=c(10,50),ylim=c(.6,4.4),yaxt="n",ylab="",xlab="Percent of successful posts",pch=19,main=if(y=="response")"Any reply" else "Public reply")
 axis(2,4:1,labels,tick=FALSE,cex.axis=.83)
 segments(100*(a$rate-1.96*a$se),4:1,100*(a$rate+1.96*a$se),4:1,lwd=1.5)
}
dev.off()

# 4. Extension 1: exact conditional randomization inference ------------------
# Each pair is compared on the full assigned sample for those two arms.
# Assume no interference and independent uniform allocations conditional on
# the observed city margins. Use distance from the null mean in both tails.
# Conditional Fisher test. Hold other arms and within-city margins fixed.
# Under the pairwise sharp null, each block contributes hypergeometric successes.
# Convolve independent distributions, retaining zero-mass positions.
test <- function(a,b,y) {
  s <- subset(d,treat %in% c(a,b))
  z <- s$treat==a
  Y <- s[[y]]
  prob <- 1
  for(i in split(seq_along(Y),s$city)) {
    m <- sum(z[i]); K <- sum(Y[i])
    q <- dhyper(0:m,K,length(i)-K,m)
    v <- numeric(length(prob)+m)
    for(j in 0:m) v[seq_along(prob)+j] <- v[seq_along(prob)+j]+prob*q[j+1]
    prob <- v
  }
  x <- seq_along(prob)-1
  mu <- sum(x*prob)
  stopifnot(abs(sum(prob)-1)<1e-9)
  data.frame(a,b,y,difference=mean(Y[z])-mean(Y[!z]),
    p=sum(prob[abs(x-mu)>=abs(sum(Y[z])-mu)-1e-9]))
}

# Fisher tests, conditional on observed prefecture margins.
ri <- do.call(rbind,lapply(ys,function(y)
 rbind(test(1,0,y),test(2,0,y),test(3,0,y),test(1,2,y))))
ri$holm <- ave(ri$p,ri$y,FUN=function(z)p.adjust(z,"holm"))
save_table(ri,"RI")

ri_report <- data.frame(contrast=c("T1 - control","T2 - control","T3 - control","T1 - T2"))
for (outcome in ys) {
  z <- ri[ri$y==outcome,]
  ri_report[[paste0(outcome,"_pp")]] <- round(100*z$difference,2)
  ri_report[[paste0(outcome,"_p")]] <- round(z$p,4)
}
save_table(ri_report,"RI_report")
print(ri_report,row.names=FALSE)

# 5. Extension 2: migrant share ----------------------------------------------
# Contrast = T1 slope minus T2 slope, using the full HC1 covariance matrix.
# The plots use pointwise intervals. Holm across 12 slopes is supplemental.
# Interaction slopes per 10 percentage points in baseline migrant share.
d$M <- (d$migrant-mean(d$migrant))/10
het <- do.call(rbind,lapply(ys,function(y)
 estimate(d,y,~(tr1+tr2+tr3)*M,paste0(tr,":M"))))
het$holm <- p.adjust(het$p,"holm")
save_table(het,"heterogeneity")

pdf("interactions.pdf",width=8,height=2.6,useDingbats=FALSE)
par(mfrow=c(1,3),mar=c(3,4,2,.6),mgp=c(1.6,.4,0),las=1)
for(j in 1:3){
 a <- subset(het,y==ys[j])
 plot(100*a$b,4:1,xlim=c(-6,6),ylim=c(.5,4.5),yaxt="n",ylab="",xlab="Percentage points",pch=19,main=c("Any reply","Public reply","Direct information")[j])
 axis(2,4:1,c("T1","T2","T3","T1-T2"),tick=FALSE,cex.axis=.85)
 abline(v=0,lty=3)
 segments(100*a$lower,4:1,100*a$upper,4:1,lwd=1.4)
}
dev.off()

slopes <- subset(het,term=="contrast")
save_table(with(slopes,data.frame(outcome=y,estimate_pp=100*b,lower_pp=100*lower,
                                 upper_pp=100*upper,p=p)),"migrant_contrasts")

# 6. Discussion: selection into successful submission ------------------------
# Critiques 1-3 concern untested appeals, unobserved signals and staff incentives.
# These are interpretive arguments, not variables observed in forum.dta.
# For critique 4, use assigned counties as denominators, including no attempt.
submission <- transform(counts[,c("treat","n","posted")],
                        unsuccessful=n-posted,posted_pct=100*posted/n)
stopifnot(all(submission$n==c(717,717,717,718)),
          all(submission$posted==c(519,525,531,528)),
          all(content[,4]==c(91,133,121,93)))
save_table(submission,"submission")
print(submission,row.names=FALSE)
# Supplemental diagnostic only. Similar rates cannot establish that the same
# counties would accept either message. No causal test of selection is claimed.
save_table(test(1,2,"posted"),"submission_RI")
# Preserve original coding of the one reply recorded without successful posting.
save_table(subset(d,posted==0 & response==1,
                  select=c(cnty,treat,attempted,posted,response,response_public)),"coding_check")

# 7. Printable tables and session information --------------------------------
# Printable full tables. All coefficients and SEs below are probability units.
pdf("results/tables.pdf",width=8.5,height=11)
page <- function(title,lines,notes){
 par(mar=rep(0,4));plot.new();plot.window(c(0,1),c(0,1))
 text(.065,.94,title,adj=0,font=2,cex=1.25)
 text(.065,.886-seq_along(lines)*.024,lines,adj=0,family="mono",cex=.79)
 text(.065,.105,notes,adj=0,cex=.8)
}
page("Table 1    Covariate balance",c(sprintf("%-15s %5s %8s %8s %8s %8s %6s %6s","Variable","N","Control","T1","T2","T3","F","p"),
 with(bal,sprintf("%-15s %5d %8.3f %8.3f %8.3f %8.3f %6.3f %6.3f",variable,N,control,T1,T2,T3,F,p))),
 "HC1 joint F tests. T1 collective action, T2 report to superiors, T3 party membership.")
cols <- c(paste0("2.",1:6),paste0("3.",1:4))
rows <- sapply(cols,function(id){
 a <- if(id %in% models$source) models[models$source==id & models$term %in% tr,c("estimate","HC1")] else adj[adj$id==id & adj$term %in% tr,c("b","se")]
 sprintf("%-6s %s",id,paste(sprintf("%7.3f (%5.3f)",a[[1]],a[[2]]),collapse="   "))
})
page("Tables 2-4    Government replies",c("CPX          T1                T2                T3",rows,"",
 "2.1-2.6 Any reply                 3.1-3.4 Public reply",
 "2.1-2.3 and 3.1-3.2 All counties   Remaining columns Successful posts",
 "2.1, 2.4, 3.1, 3.3 Unadjusted      2.2, 2.5 Prefecture effects",
 "2.3, 3.2 Add demographics          2.6, 3.4 Also add forum features","",
 "Table 4     Silence    Deferral    Referral    Direct information",
 sprintf("%-10s %7d %11d %11d %12d",c("Control","T1","T2","T3"),content[,1],content[,2],content[,3],content[,4])),
 "Treatment coefficients with HC1 SEs in parentheses. Table 4 reports counts across all assignments.")
dev.off()

capture.output(sessionInfo(),file="results/session.txt")

message("Verified 27 balance tests, 30 treatment estimates and HC1 SEs, and submission counts.")
