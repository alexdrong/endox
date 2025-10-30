################################################################################
## 00) Setup & Package Loading
################################################################################

require(foreach)
library(pwr)

################################################################################
## 01) Input Data: Variance Components per Tissue
################################################################################


load("/output/var.comp.endo.methy.RData")
load("/output/var.comp.fat.methy.RData")
load("/output//var.comp.disease.methy.RData")

################################################################################
## 02) Identify Dominant Variance Component per Probe
################################################################################


max.comp.endo <- foreach(i = 1:nrow(var.comp.endo), .combine = c) %do% {
  if (i %% 1000 == 0) print(i)
  max <- which.max(var.comp.endo[i, 2:4])
  ifelse(length(max) == 0 | max(var.comp.endo[i, 2:4]) == 0, NA, max)
}

max.comp.fat <- foreach(i = 1:nrow(var.comp.fat), .combine = c) %do% {
  if (i %% 1000 == 0) print(i)
  max <- which.max(var.comp.fat[i, 2:4])
  ifelse(length(max) == 0 | max(var.comp.fat[i, 2:4]) == 0, NA, max)
}

max.comp.disease <- foreach(i = 1:nrow(var.comp.disease), .combine = c) %do% {
  if (i %% 1000 == 0) print(i)
  max <- which.max(var.comp.disease[i, 2:4])
  ifelse(length(max) == 0 | max(var.comp.disease[i, 2:4]) == 0, NA, max)
}

################################################################################
## 03) Estimate Number of Methylation Probe Sets
################################################################################


max.comp <- mean(
  table(unlist(max.comp.endo))[2],
  table(unlist(max.comp.fat))[2],
  table(unlist(max.comp.disease))[2]
)

################################################################################
## 04) Power Curves: Case-Control Association Tests
################################################################################


n.meth.psets <- max.comp
alpha <- 0.05

## Single summary: minimum detectable standardized effect (d) at 80% power (n=500)
out.cascon <- pwr.t.test(
  n         = 500,
  sig.level = alpha / n.meth.psets,
  power     = 0.8,
  type      = "two.sample"
)
paste("Powered to detect standardized effect size of", round(out.cascon$d, 2))

## Full curves
x     <- seq(0.01, 1, by = 0.01)
y100  <- sapply(x,  function(z) pwr.t.test(n =  100, sig.level = alpha / n.meth.psets, d = z, type = "two.sample")$power)
y500  <- sapply(x,  function(z) pwr.t.test(n =  500, sig.level = alpha / n.meth.psets, d = z, type = "two.sample")$power)
y1000 <- sapply(x,  function(z) pwr.t.test(n = 1000, sig.level = alpha / n.meth.psets, d = z, type = "two.sample")$power)

################################################################################
## 05) Plot: Overall Power vs Effect Size
################################################################################

pdf("plots/power.meth.all.pdf", width = 28)
par(mfrow = c(1, 4))
par(mar = c(5, 6, 4, 2))

plot(x, y1000, type = "l",
     xlab = "Standardized effect size", ylab = "Power",
     main = "Case/Control association",
     col = "purpl
