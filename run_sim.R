source("rgev_simulation.R")
library(parallel)
asd <- read.csv("asd_table.csv")
grid <- expand.grid(n=c(50,200), r=c(1,3,5,7), k0=c(-0.4,-0.3,-0.2,0,0.2,0.4))
res <- mclapply(seq_len(nrow(grid)), function(i){
  g <- grid[i,]; a <- asd[abs(asd$k0-g$k0)<1e-9 & asd$r==g$r,]
  est <- sim_setting(g$k0, g$n, g$r, R=2000, seed=1000*g$r+g$n+round(100*g$k0))
  kmaxhit <- sum(abs(est[,"k"])>0.949, na.rm=TRUE)
  cbind(r=g$r, summarize_setting(est,g$k0,g$n,a$asd_k,a$asd_z), kmaxhit=kmaxhit)
}, mc.cores=2)
out <- do.call(rbind,res)
out$relbias_z <- 100*out$bias_z/sapply(out$k0,function(k) zp(c(0,1,k)))
write.csv(out,"sim_results.csv",row.names=FALSE)
print(out,digits=3)
