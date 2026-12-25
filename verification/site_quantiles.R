# Independent check of the 2009 female product-limit quantiles.
suppressPackageStartupMessages(library(survival))
all <- read.csv('inputs/itp.csv')
data <- all[all$year==2009,]
ref <- read.csv('verification/primary2009.csv')
ref <- ref[ref$sex=='f',]
stopifnot(nrow(ref)==16,nrow(data)==688)
for (i in seq_len(nrow(ref))) {
  s <- ref[i,]
  group <- data[data$arm==s$arm & (s$site=='All' | data$site==s$site),]
  stopifnot(nrow(group)==s$n, sum(group$event==0)==s$removed)
  km <- survfit(Surv(days,event)~1,data=group)
  obs <- sapply(c(.5,.1),function(t)km$time[which(km$surv<=t+1e-12)[1]])
  stopifnot(all(obs==c(s$archived_KM_median,s$archived_KM_90)))
}
cat('PASS 2009 female quantiles in 12 site-specific and 4 pooled groups\n')
