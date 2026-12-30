o <- read.csv("sim_results.csv")
ks <- c(-0.4,-0.3,-0.2,0,0.2,0.4)
cols <- c("#08519c","#3182bd","#6baed6","#636363","#de2d26","#a50f15")
pchs <- c(15,16,17,4,1,2)
draw <- function(fname, dev) {
  dev(fname, width = 7.5, height = 6.2)
  par(mfrow = c(2, 2), mar = c(4, 4.2, 2.2, 0.8), mgp = c(2.4, 0.8, 0))
  for (n in c(50, 200)) for (v in c("ratio_k", "ratio_z")) {
    plot(NA, xlim = c(1, 7), ylim = c(0.95, 1.7), xaxt = "n",
         xlab = expression(r), ylab = "SD ratio",
         main = if (v == "ratio_k") bquote("shape " * italic(k) * ",  " * italic(n) == .(n)) else bquote("return level " * italic(z)[0.01] * ",  " * italic(n) == .(n)),
         cex.main = 1)
    axis(1, at = c(1, 3, 5, 7))
    abline(h = 1, col = "grey60", lty = 2)
    for (i in seq_along(ks)) {
      s <- o[abs(o$k0 - ks[i]) < 1e-9 & o$n == n, ]; s <- s[order(s$r), ]
      lines(s$r, s[[v]], col = cols[i], lwd = 1.6)
      points(s$r, s[[v]], col = cols[i], pch = pchs[i])
    }
    if (n == 50 && v == "ratio_k")
      legend("topright", legend = sapply(ks, function(k) as.expression(bquote(italic(k)[0] == .(sprintf("%.1f", k))))), col = cols, pch = pchs,
             lwd = 1.6, bty = "n", cex = 0.85, ncol = 2)
  }
  dev.off()
}
draw("fig_sim_ratio.pdf", pdf)
draw("fig_sim_ratio.png", function(f, width, height) png(f, width = width, height = height, units = "in", res = 110))
