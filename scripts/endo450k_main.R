################################################################################
## 00) Setup & Inputs
################################################################################

getwd()                               # Inspect current working directory

## Packages
require(foreach)
require(limma)
require(lme4)
require(doMC)
require(RColorBrewer)

source("scripts/utils/qq.R") # Expects qq.ci()                     
source("scripts/utils/cluster.R") # Expects plot.cluster.colors()

## Data files
load("data/beta.av.RData")              # Provides beta.av (probes x samples)
phe <- read.table("data/pheno.txt", header=TRUE, sep="\t")
phe <- phe[!duplicated(phe$Tissue_Sample),]
rownames(phe) <- phe$Tissue_Sample

load("data/anno.manhattan.RData")       # Provides anno
surg <- read.table("../surgeon.txt", header=TRUE, sep="\t")
load("data/beta.RData")                 # Provides beta



################################################################################
## 01) Sanity Checks & Alignment
################################################################################

head(phe)                              # Peek at phenotype
rownames(phe)                          # Confirm rownames are set
colnames(beta.av)                      # Confirm sample IDs in beta matrix

phe <- phe[colnames(beta.av),]         # Reorder phenotype to beta sample order
dim(beta.av)                           # Probes x Samples
dim(phe)                               # Samples x Covariates


################################################################################
## 02) Group Definitions (by Tissue5)
################################################################################

endo.norm <- rownames(phe)[phe$Tissue5=="Endometrium"]          # "normal" endometrium
endo.oma  <- rownames(phe)[phe$Tissue5=="Endometrioma"]         # endometrioma
endo.tiss <- rownames(phe)[phe$Tissue5=="Endometriosis tissue"] # lesion tissue


################################################################################
## 03) Differential Methylation: Endometrium vs Endometriosis Tissue (limma)
################################################################################

devar <- c(rep(0,length(endo.norm)), rep(1,length(endo.tiss)))  # 0/1 group indicator
test.beta <- beta.av[,c(endo.norm,endo.tiss)]                   # subset columns (samples)

res.norm.tiss <- foreach(i=1:nrow(beta.av), .combine=cbind) %do% {   # Loop probes and collect coef tables
  if(i%%100==0)print(i)                                              # Progress every 100 rows
  (summary(lm(test.beta[i,]~devar)))$coefficients[2,]                # Coef for 'devar' (slope), all stats
}

design <- model.matrix(~devar)                 # Limma design for two groups (intercept + devar)
fit.norm.tiss <- lmFit(test.beta, design)      # Probe-wise linear model
fit.norm.tiss <- eBayes(fit.norm.tiss)         # Empirical Bayes moderation
print(topTable(fit.norm.tiss, coef='devar'))   # Show top differentially methylated probes


png("plots/qq.norm.tiss.png")
qq.ci(fit.norm.tiss$p.value[,'devar'])         # QQ plot of p-values for the 'devar' contrast
dev.off()


################################################################################
## 04) Differential Methylation: Endometrium vs Endometrioma (limma)
################################################################################

devar <- c(rep(0,length(endo.norm)), rep(1,length(endo.oma)))
test.beta <- beta.av[,c(endo.norm,endo.oma)]

design <- model.matrix(~devar)
fit.norm.oma <- lmFit(test.beta, design)
fit.norm.oma <- eBayes(fit.norm.oma)
print(topTable(fit.norm.oma, coef='devar'))


png("plots/qq.norm.oma.png")
qq.ci(fit.norm.oma$p.value[,'devar'])
dev.off()

sum(fit.norm.oma$p.value[,'devar']<1E-7,na.rm=TRUE)  # Count very significant sites (arbitrary threshold)


################################################################################
## 05) Placeholder Covariate-Adjusted Analysis (structure only)
################################################################################

test.beta <- beta.av[,c(endo.norm,endo.tiss)]
test.mens <- phe[c(endo.norm,endo.tiss), "Mensphase4"]  # Extract covariate (not used in design below)
devar <- c(rep(0,length(endo.norm)), rep(1,length(endo.tiss)))

design <- model.matrix(~devar)                
fit.norm.tiss.adj <- lmFit(test.beta, design)

fit.norm.tiss.adj <- eBayes(fit.norm.tiss.adj)
print(topTable(fit.norm.tiss.adj, coef='devar'))

png("plots/qq.norm.tiss.adj.png")
qq.ci(fit.norm.tiss.adj$p.value[,'devar'])
dev.off()

head(phe)


################################################################################
## 06) Paired Analysis: Case Endometrium (_E) vs Disease-Tissue (_X)
################################################################################

cases <- rownames(phe)[phe$Case.Control==0]        # Case sample IDs
cases.nt <- cases[grep("_E$",cases)]               # Case endometrium
cases.dt <- gsub("_E$","_X",cases.nt)              # Matched disease-tissue IDs by renaming suffix

beta.dif <- beta.av[,cases.dt] - beta.av[,cases.nt]    # Within-case differences (X - E)

devar <- rep(1,length(cases.dt))                    # Dummy regressor (constant 1, one-sample test)
design <- model.matrix(~devar)                      # Intercept + constant devar → effectively one-sample test

fit.norm.dis.pair <- lmFit(beta.dif, design)

fit.norm.dis.pair.adj <- eBayes(fit.norm.dis.pair.adj)
print(topTable(fit.norm.dis.pair.adj, coef='devar'))

png("qq.norm.dis.pair.adj.png")
qq.ci(fit.norm.dis.pair.adj$p.value[,'devar'])
dev.off()


################################################################################
## 07) Gene-Level Plots: PGR & HOXA10 Boxplots
################################################################################

head(anno)
head(anno)

controls <- rownames(phe)[phe$Case.Control==1]         # Control sample IDs
controls.nt <- cases[grep("_E$",controls)]

PGR <- which(anno$genes=="PGR")                         # Indices of probes mapped to PGR

pdf("plots/pgr.box.pdf",width=7)
#par(mfrow=c(length(PGR),1))
for(i in PGR){
  p.t <- t.test(beta.av[i,controls.nt], beta.av[i,cases.nt])$p.value   # Two-sample t-test control vs case (E-only)
  boxplot(beta.av[i,controls.nt], beta.av[i,cases.nt],
          main=i,
          xlab=paste("p =",p.t, " ", anno[i,"UCSC_RefGene_Group"]),
          names=c("control","case"))
}
dev.off()

HOX <- which(anno$genes=="HOXA10")                     # Indices for HOXA10

pdf("plots/hox.box.pdf",width=7)
for(i in HOX){
  p.t <- t.test(beta.av[i,controls.nt], beta.av[i,cases.nt])$p.value
  boxplot(beta.av[i,controls.nt], beta.av[i,cases.nt],
          main=i,
          xlab=paste("p =",p.t, " ", anno[i,"UCSC_RefGene_Group"]),
          names=c("control","case"))
}
dev.off()

anno[HOX,]                                             # Inspect HOXA10 probe rows

phe.av <- phe                                          # Save a copy for later sections


################################################################################
## 08) Mixed-Effects Models: Variance Components (lme4)
################################################################################

## Switch rownames to Sample.ID for this section
rownames(surg) <- surg[,1]
phe <- read.table("../pheno.txt", header=TRUE, sep="\t")
rownames(phe) <- phe$Sample.ID

head(phe)

var.comp <- foreach(i=1:nrow(beta),.combine=rbind) %do% {
  if(i%%100==0)print(i)
  samples <- !is.na(beta[i,])   # Exclude missing for this probe
  re.model <- try(
    VarCorr(
      lmer(beta[i,samples] ~ 1 +
             (1|phe$Code[samples]) +
             (1|phe$Subject[samples]) +
             (1|phe$Tissue_Sample[samples]) +
             (1|phe$Sample.Split[samples]))
    )
  )
  if(!inherits(re.model,"try-error")) {
    o <- c(as.numeric(re.model), attr(re.model, "sc"))  # Random-effect variances + residual SD
    #names(o) <- c(attr(re.model, "names"),"Residual")  # Names dropped; matrix used downstream
    o
  } else {
    rep(NA,4)
  }
}

save(var.comp, file="data/var.comp.RData")

total.var <- apply(beta,1,sd)                          # SD per probe (total variability)
var.exp <- apply(var.comp,2,function(x){x/total.var})  # Proportion variance explained per component

pdf("plots/var.exp.box.pdf")
boxplot(var.exp[,1],var.exp[,2],var.exp[,3],var.exp[,4],
        names=c("Tissue","Subject","Split","Rep"))
dev.off()

pdf("plots/var.exp.dens.pdf")
plot(density(na.omit(var.exp[,1])),xlim=c(0,0.05))
lines(density(na.omit(var.exp[,2])), col=2)
lines(density(na.omit(var.exp[,3])), col=3)
lines(density(na.omit(var.exp[,4])), col=4)
legend("topright",legend=c("Tissue","Subject","Split","Rep"), col=1:4, lty=1)
dev.off()

pdf("plots/var.box.pdf")
boxplot(var.comp[,1],var.comp[,2],var.comp[,3],var.comp[,4],var.comp[,5],
        names=c("Tissue","Subject","Split","Rep","Residuals"))
dev.off()


################################################################################
## 09) Mixed-Effects: Endometrium Subset (parallel) & Bootstraps
################################################################################

registerDoMC(cores=12)                                # Parallel backend for %dopar%

endo.phe  <- phe[phe$Tissue5=="Endometrium", ]        # Endometrium only
endo.beta <- beta[, phe$Tissue5=="Endometrium"]       # Match columns by condition

## Single-probe debug variables (not inside a loop)
response <- endo.beta[i,samples]
cc <- endo.phe$Case.Control[samples]
split <- endo.phe$Sample.Split[samples]
subj <- endo.phe$Subject[samples]

## Parallel variance components for endometrium subset
var.comp.endo <- foreach(i=1:nrow(endo.beta),.combine=rbind, .inorder=FALSE) %dopar% {
  if(i%%100==0)print(i)
  samples <- !is.na(endo.beta[i,])
  response <- endo.beta[i,samples]
  cc <- endo.phe$Case.Control[samples]
  split <- endo.phe$Sample.Split[samples]
  subj <- endo.phe$Subject[samples]
  ##re.model <- try(VarCorr(lmer(endo.beta[i,samples] ~ 1 + + (1|endo.phe$Sample.Split[samples]) + (1|endo.phe$Subject[samples]))))
  re.model <- try(VarCorr(lmer(response ~ 1  + (1|split) + (1|subj))))
  if(!inherits(re.model,"try-error")) {
    o <- c(i,as.numeric(re.model), attr(re.model, "sc")^2)  # Include probe index; residual variance as sigma^2
    #names(o) <- c(attr(re.model, "names"),"Residual")
    o
  } else {
    ##print(i)
    rep(NA,4)
  }
}

endo.beta.qc <- endo.beta[total.var.endo>quantile(total.var.endo,0.1,na.rm=TRUE),]

var.comp.endo.qc <- foreach(i=1:nrow(endo.beta.qc),.combine=rbind, .inorder=FALSE) %dopar% {
  if(i%%100==0)print(i)
  samples <- !is.na(endo.beta.qc[i,])
  response <- endo.beta.qc[i,samples]
  cc <- endo.phe$Case.Control[samples]
  split <- endo.phe$Sample.Split[samples]
  subj <- endo.phe$Subject[samples]
  ##re.model <- try(VarCorr(lmer(endo.beta.qc[i,samples] ~ 1 + + (1|endo.phe$Sample.Split[samples]) + (1|endo.phe$Subject[samples]))))
  re.model <- try(VarCorr(lmer(response ~ 1  + (1|split) + (1|subj))))
  if(!inherits(re.model,"try-error")) {
    o <- c(i,as.numeric(re.model), attr(re.model, "sc")^2)
    #names(o) <- c(attr(re.model, "names"),"Residual")
    o
  } else {
    ##print(i)
    rep(NA,4)
  }
}

## Bootstrap variance components per probe (endometrium)
var.comp.endo.boot.1 <- foreach(i=1:nrow(endo.beta), .inorder=FALSE) %dopar% {
  if(i%%100==0)print(i)
  samples <- !is.na(endo.beta[i,])
  response <- endo.beta[i,samples]
  cc <- endo.phe$Case.Control[samples]
  split <- endo.phe$Sample.Split[samples]
  subj <- endo.phe$Subject[samples]
  out <- try(lmer(response ~ 1  + cc + (1|split) + (1|subj)))
  if(!inherits(out,"try-error")) {
    out.boot <- (bootMer(out,function(x){as.numeric(VarCorr(x))}, nsim=100))
    out.boot
  } else {
    ##print(i)
    NA
  }
}

save(var.comp.endo.boot, file="data/var.comp.endo.boot.RData")

## Single-probe example fit + bootstrap
response <- endo.beta[i,samples]
cc <- endo.phe$Case.Control[samples]
split <- endo.phe$Sample.Split[samples]
subj <- endo.phe$Subject[samples]
out <- lmer(response ~ 1  + cc + (1|split) + (1|subj))

out.boot <- (bootMer(out,function(x){as.numeric(VarCorr(x))}, nsim=100))

## Example from lme4 docs (dyestuff)
##out <- (lmer(endo.beta[i,samples] ~ 1 +  endo.phe$Case.Control[samples]+ (1|endo.phe$Sample.Split[samples]) + (1|endo.phe$Subject[samples])))
fm01ML <- lmer(Yield ~ 1|Dyestuff$Batch, REML = FALSE)
fm01ML
bootMer(fm01ML,function(x){as.numeric(VarCorr(x))})

save(var.comp.endo, file="data/var.comp.endo.RData")

total.var.endo <- apply(endo.beta,1,var)            # Per-probe variance within endometrium subset

var.exp.endo <- apply(var.comp.endo,2,function(x){x/total.var.endo})  # Fraction of variance explained
head(var.comp.endo)
head(total.var.endo)
head(var.exp.endo)

pdf("plots/var.exp.endo.dens.pdf")
plot(density(na.omit(var.exp.endo[,2])),xlim=c(0,0.5), col=1, xlab="Variance Explained", main="")
lines(density(na.omit(var.exp.endo[,3])), col=2)
lines(density(na.omit(var.exp.endo[,4])), col=3)
legend("topright",legend=c("Split","Subject","Residuals (Replicate)"), col=1:3, lty=1)
dev.off()

pdf("plots/total.sd.endo.dens.pdf")
plot(density(na.omit(sqrt(total.var.endo))), col=1, xlab="Total Standrad Deviation", main="")
dev.off()


################################################################################
## 10) Split & Replicate Diagnostics
################################################################################

endo.split.subjects <- intersect(endo.phe[endo.phe$Split==1,"Subject"],
                                 endo.phe[endo.phe$Split==2,"Subject"])

endo.split.pairs <- foreach(i=endo.split.subjects, .combine=rbind) %do% {
  as.character(endo.phe[endo.phe$Subject %in% i,"Sample.ID"])
}

endo.beta.split.dif <- na.omit(endo.beta[,endo.split.pairs[,1]] - endo.beta[,endo.split.pairs[,2]])

png("split.dif.box")
boxplot(endo.beta.split.dif)
dev.off()

png("split.dif.dens.png")
plot(density(endo.beta.split.dif[,1]))
for(i in 2:ncol(endo.beta.split.dif)) {
  lines(density(endo.beta.split.dif[,i]),col=i)
}
dev.off()

endo.rep.samples <- as.character(
  endo.phe[endo.phe$"Subject" %in%
             intersect(endo.phe[endo.phe$Rep1==1,"Subject"],
                       endo.phe[endo.phe$Rep2==1,"Subject"]),
           "Sample.ID"]
)
endo.beta.rep.dif <- na.omit(cbind(
  endo.beta[,endo.rep.samples[1]] - endo.beta[,endo.rep.samples[2]],
  endo.beta[,endo.rep.samples[1]] - endo.beta[,endo.rep.samples[3]],
  endo.beta[,endo.rep.samples[2]] - endo.beta[,endo.rep.samples[3]]
))

png("split.rep.dif.dens.png")
plot(density(endo.beta.split.dif[,1]))
for(i in 2:ncol(endo.beta.split.dif)) {
  lines(density(endo.beta.split.dif[,i]),col=1)
}
for(i in 1:ncol(endo.beta.rep.dif)) {
  lines(density(endo.beta.rep.dif[,i]),col='red')
}
dev.off()


################################################################################
## 11) PCA (Averaged Sets & Subsets)
################################################################################

## Endometrium averaged
endo.beta.av <- beta.av[, phe.av$Code=="E"]
endo.phe.av  <- phe.av[phe.av$Code=="E", ]

endo.pca <- prcomp(t(na.omit(endo.beta.av)))
endo.pca.varexp <- endo.pca$sdev^2 / sum(endo.pca$sdev^2)

cols <- brewer.pal(4, "Set2")[endo.phe.av$Mensphase4]     # Color by Mensphase4 (assumed 1..4)
pdf("endo.pca.080414.pdf")
plot(predict(endo.pca)[,1],predict(endo.pca)[,2],
     xlab=paste("PC1",round(endo.pca.varexp[1],2)*100, "% Variance Explained"),
     ylab=paste("PC2",round(endo.pca.varexp[2],2)*100, "% Variance Explained"),
     col=cols, pch=19)
dev.off()

cols <- as.numeric(endo.phe.av$Case.Control) +2          # Color by case/control
pdf("endo.pca.080414.cc.pdf")
plot(predict(endo.pca)[,1],predict(endo.pca)[,2],
     xlab=paste("PC1",round(endo.pca.varexp[1],2)*100, "% Variance Explained"),
     ylab=paste("PC2",round(endo.pca.varexp[2],2)*100, "% Variance Explained"),
     col=cols, pch=19)
dev.off()

## Fat averaged
fat.beta.av <- beta.av[, phe.av$Code=="F"]
fat.phe.av  <- phe.av[phe.av$Code=="F", ]

fat.pca <- prcomp(t(na.omit(fat.beta.av)))
fat.pca.varexp <- fat.pca$sdev^2 / sum(fat.pca$sdev^2)

cols <- brewer.pal(4, "Set2")[fat.phe.av$Mensphase4]
pdf("fat.pca.080414.pdf")
plot(predict(fat.pca)[,1],predict(fat.pca)[,2],
     xlab=paste("PC1",round(fat.pca.varexp[1],2)*100, "% Variance Explained"),
     ylab=paste("PC2",round(fat.pca.varexp[2],2)*100, "% Variance Explained"),
     col=cols, pch=19)
dev.off()

cols <- as.numeric(fat.phe.av$Case.Control) +2
pdf("fat.pca.080414.cc.pdf")
plot(predict(fat.pca)[,1],predict(fat.pca)[,2],
     xlab=paste("PC1",round(fat.pca.varexp[1],2)*100, "% Variance Explained"),
     ylab=paste("PC2",round(fat.pca.varexp[2],2)*100, "% Variance Explained"),
     col=cols, pch=19)
dev.off()

## Disease averaged
dise.beta.av <- beta.av[, phe.av$Code=="X"]
dise.phe.av  <- phe.av[phe.av$Code=="X", ]

dise.pca <- prcomp(t(na.omit(dise.beta.av)))
dise.pca.varexp <- dise.pca$sdev^2 / sum(dise.pca$sdev^2)

cols <- brewer.pal(4, "Set2")[dise.phe.av$Mensphase4]
pdf("dise.pca.080414.pdf")
plot(predict(dise.pca)[,1],predict(dise.pca)[,2],
     xlab=paste("PC1",round(dise.pca.varexp[1],2)*100, "% Variance Explained"),
     ylab=paste("PC2",round(dise.pca.varexp[2],2)*100, "% Variance Explained"),
     col=cols, pch=19)
dev.off()

cols <- as.numeric(dise.phe.av$Case.Control) +2
pdf("dise.pca.080414.cc.pdf")
plot(predict(dise.pca)[,1],predict(dise.pca)[,2],
     xlab=paste("PC1",round(dise.pca.varexp[1],2)*100, "% Variance Explained"),
     ylab=paste("PC2",round(dise.pca.varexp[2],2)*100, "% Variance Explained"),
     col=cols, pch=19)
dev.off()

cols <- as.numeric(dise.phe.av$Tissue5)   # Color by Tissue5 categories
pdf("dise.pca.080414.tis.pdf")
plot(predict(dise.pca)[,1],predict(dise.pca)[,2],
     xlab=paste("PC1",round(dise.pca.varexp[1],2)*100, "% Variance Explained"),
     ylab=paste("PC2",round(dise.pca.varexp[2],2)*100, "% Variance Explained"),
     col=cols, pch=19)
dev.off()


################################################################################
## 12) Surgery/QC Plots (Picogreen & CpG Detection vs Metadata)
################################################################################

levels(surg$Surgeon) <- c("A","B","C","D","E","F","G","H","I")
rownames(surg) <- surg[,1]
phe.surg <- merge(phe, surg, by.y="RecruitNo", by.x="Subject")

pdf("qc.yield.pdf")
plot(as.numeric(phe.surg$Surgeon), phe.surg$Picogreen, col=phe.surg$Tissue5, pch=19,
     xlab="Surgeon", ylab="Picogreen")
legend("topleft",legend=levels(phe.surg$Tissue5), col=1:nlevels(phe.surg$Tissue5),pch=19)
plot(as.numeric(phe.surg$Surgery_time), phe.surg$Picogreen, col=phe.surg$Tissue5, pch=19,,
     xlab="Surgery time", ylab="Picogreen")
plot(as.numeric(phe.surg$Surgeon), phe.surg$"Detected.CpG..0.01.", col=phe.surg$Tissue5, pch=19,
     xlab="Surgeon", ylab="Detected CpGs")
plot(as.numeric(phe.surg$Surgery_time), phe.surg$"Detected.CpG..0.01.", col=phe.surg$Tissue5, pch=19,
     xlab="Surgery time", ylab="Detected CpGs")

plot(as.numeric(phe.surg$"Tissue.Weight"), phe.surg$Picogreen, col=phe.surg$Tissue5, pch=19,
     xlab="Tissue Weight", ylab="Picogreen")
plot(as.numeric(phe.surg$"Tissue.Weight"), phe.surg$"Detected.CpG..0.01.", col=phe.surg$Tissue5, pch=19,
     xlab="Tissue Weight", ylab="Detected CpGs")

plot(as.numeric(phe.surg$"Mensphase4"), phe.surg$Picogreen, col=phe.surg$Tissue5, pch=19,
     xlab="Mensphase4", ylab="Picogreen")
plot(as.numeric(phe.surg$"Mensphase4"), phe.surg$"Detected.CpG..0.01.", col=phe.surg$Tissue5, pch=19,
     xlab="Mensphase4", ylab="Detected CpGs")
dev.off()


################################################################################
## 13) QC PCA (Open/Closed Markers by Replicate)
################################################################################

endo.pca <- prcomp(t(na.omit(endo.beta)))
endo.pca.varexp <- endo.pca$sdev^2 / sum(endo.pca$sdev^2)

endo.cols <- rainbow(nlevels(endo.phe$Subject))   # One color per subject

png("plots/PCA_endo.png")
plot(predict(endo.pca)[,1],predict(endo.pca)[,2],
     pch=c(20,4,4)[endo.phe$Rep+1],                 # Replicate status coded by marker
     col=endo.cols[endo.phe$Subject],
     xlab=paste("PC1",round(endo.pca.varexp[1],2)*100, "% Variance Explained"),
     ylab=paste("PC2",round(endo.pca.varexp[2],2)*100, "% Variance Explained"),
     cex=1.5)
dev.off()

## Fat subset
fat.beta <- beta[, phe$Code=="F"]
fat.phe  <- phe[phe$Code=="F", ]
fat.pca <- prcomp(t(na.omit(fat.beta)))
fat.pca.varexp <- fat.pca$sdev^2 / sum(fat.pca$sdev^2)

fat.cols <- rainbow(nlevels(fat.phe$Subject))

png("plots/PCA_fat.png")
plot(predict(fat.pca)[,1],predict(fat.pca)[,2],
     pch=c(20,4,4)[fat.phe$Rep+1],
     col=fat.cols[fat.phe$Subject],
     xlab=paste("PC1",round(fat.pca.varexp[1],2)*100, "% Variance Explained"),
     ylab=paste("PC2",round(fat.pca.varexp[2],2)*100, "% Variance Explained"),
     cex=1.5)
dev.off()

## Disease subset (exclude EX0059)
dise.beta <- beta[, phe$Code=="X" & phe$Subject != "EX0059"]
dise.phe  <- phe[phe$Code=="X" & phe$Subject != "EX0059", ]
dise.pca <- prcomp(t(na.omit(dise.beta)))
dise.pca.varexp <- dise.pca$sdev^2 / sum(dise.pca$sdev^2)

dise.cols <- rainbow(nlevels(dise.phe$Subject))

png("plots/PCA_dise.png")
plot(predict(dise.pca)[,1],predict(dise.pca)[,2],
     pch=c(20,4,4)[dise.phe$Rep+1],
     col=dise.cols[dise.phe$Subject],
     xlab=paste("PC1",round(dise.pca.varexp[1],2)*100, "% Variance Explained"),
     ylab=paste("PC2",round(dise.pca.varexp[2],2)*100, "% Variance Explained"),
     cex=1.5)
dev.off()


################################################################################
## 14) Split Metrics (from qc.R)
################################################################################

split.samples <- intersect(unique(phe[phe$Split==2,"Tissue_Sample"]),
                           unique(phe[phe$Split==1,"Tissue_Sample"]))

split.pico <- foreach(j=split.samples, .combine=rbind) %do% {
  c(phe[phe$"Tissue_Sample"==j & phe$Rep==0 & phe$Split==1,"Picogreen"]*100,
    phe[phe$"Tissue_Sample"==j & phe$Rep==0 & phe$Split==2,"Picogreen"]*100)
}  

rownames(split.pico) <- split.samples

split.pico <- split.pico[-26,]   # Remove a problematic row (hard-coded index)

split.tiss <- phe[phe$"Tissue_Sample" %in% split.samples & phe$Rep==0 & phe$Split==1,]
rownames(split.tiss) <- split.tiss$"Tissue_Sample"
split.tiss <- split.tiss[split.samples,"Tissue5"]

split.tiss <- split.tiss[split.tiss != "Endometriosis nodule"]
split.tiss <- factor(split.tiss)
levels(split.tiss) <- c("Ovarian", "Peritoneal", "Endometrium", "Fat")

cols <- brewer.pal(4, "Set1")

pdf("plots/DNAqual_splits.pdf",width=14)
par(mfcol=c(1,2))
stripchart(list(split.pico[,1],split.pico[,2]),vertical=TRUE,pch=19,method="overplot",
           main="Yield (in ng)", col="white")
points(rep(1,nrow(split.pico)),split.pico[,1],col=cols[split.tiss[-26]], pch=19)
points(rep(2,nrow(split.pico)),split.pico[,2],col=cols[split.tiss[-26]], pch=19)
segments(1,split.pico[,1],2,split.pico[,2],col=cols[split.tiss])
legend("topleft",legend=levels(split.tiss),col=cols,pch=19)

stripchart(list(split.cpg[,1],split.cpg[,2]),vertical=TRUE,pch=19,method="overplot",
           main="Detected CpGs at 1%.", col="white")
points(rep(1,nrow(split.cpg)),split.cpg[,1],col=cols[split.tiss], pch=19)
points(rep(2,nrow(split.cpg)),split.cpg[,2],col=cols[split.tiss], pch=19)
segments(1,split.cpg[,1],2,split.cpg[,2],col=cols[split.tiss])

dev.off()

pdf("plots/DNAqual_weight.pdf")
plot(phe$Tissue)


################################################################################
## 15) Clustering & Extra PCA (Averaged Set)
################################################################################

phe.av.clust  <- phe.av[phe.av$Tissue5 != "Endometriosis nodule" & phe.av$Tissue_Sample != "EX0059_X",]
beta.av.clust <- beta.av[,rownames(phe.av.clust)]

phe.av.clust$Tissue5 <- factor(phe.av.clust$Tissue5)
levels(phe.av.clust$Tissue5) <- c("Ovarian", "Peritoneal", "Endometrium", "Fat")

pdf("plots/clust1.pdf", width=14)
plot.cluster.colors(beta.av.clust, colors=cols[phe.av.clust$Tissue5])   # Dendrogram colored by Tissue5
dev.off()

pdf("plots/clust2.pdf", width=14)
plot.cluster.colors(beta.av.clust, colors=phe.av.clust$Mensphase3)      # Dendrogram colored by Mensphase3
legend("top",legend=c("menstrual", "follicular", "luteal"),col=1:3, pch=15)
dev.off()

pdf("plots/clust2_endo.pdf", width=7)
plot.cluster.colors(beta.av.clust[,phe.av.clust$Tissue5=="Endometrium"],
                    colors=phe.av.clust$Mensphase3[phe.av.clust$Tissue5=="Endometrium"])
legend("topright",legend=c("menstrual", "follicular", "luteal"),col=1:3, pch=15)
dev.off()

png("plots/pca2_endo.png")
pc<-predict(prcomp(t(na.omit(beta.av.clust[,phe.av.clust$Tissue5=="Endometrium"]))))
plot(pc[,1], pc[,2],
     col=phe.av.clust$Mensphase3[phe.av.clust$Tissue5=="Endometrium"], pch=20, cex=1.5,
     xlab="PC 1", ylab="PC 2")
legend("topright",legend=c("menstrual", "follicular", "luteal"),col=cols[1:3], pch=15)
dev.off()

png("plots/pca2_endo_all.png")
pc<-predict(prcomp(t(na.omit(beta[,phe$Tissue5=="Endometrium"]))))
plot(pc[,1], pc[,2],
     col=cols[phe$Mensphase3[phe$Tissue5=="Endometrium"]], pch=20, cex=1.5,
     xlab="PC 1", ylab="PC 2")
legend("topright",legend=c("menstrual", "follicular", "luteal"),col=cols[1:3], pch=20)
dev.off()

png("plots/pca2_fat.png")
pc<-predict(prcomp(t(na.omit(beta.av.clust[,phe.av.clust$Tissue5=="Fat"]))))
plot(pc[,1], pc[,2],
     col=phe.av.clust$Mensphase3[phe.av.clust$Tissue5=="Fat"], pch=20, cex=1.5,
     xlab="PC 1", ylab="PC 2")
legend("topright",legend=c("menstrual", "follicular", "luteal"),col=1:3, pch=15)
dev.off()

png("plots/pca2_ov.png")
pc<-predict(prcomp(t(na.omit(beta.av.clust[,phe.av.clust$Tissue5=="Ovarian"]))))
plot(pc[,1], pc[,2],
     col=phe.av.clust$Mensphase3[phe.av.clust$Tissue5=="Ovarian"], pch=20, cex=1.5,
     xlab="PC 1", ylab="PC 2")
legend("topright",legend=c("menstrual", "follicular", "luteal"),col=1:3, pch=15)
dev.off()

png("plots/pca2_pc.png")
pc<-predict(prcomp(t(na.omit(beta.av.clust[,phe.av.clust$Tissue5=="Peritoneal"]))))
plot(pc[,1], pc[,2],
     col=phe.av.clust$Mensphase3[phe.av.clust$Tissue5=="Peritoneal"], pch=20, cex=1.5,
     xlab="PC 1", ylab="PC 2")
legend("topright",legend=c("menstrual", "follicular", "luteal"),col=1:3, pch=15)
dev.off()

## Case-control coloring
pdf("plots/clust3.pdf", width=14)
plot.cluster.colors(beta.av.clust, colors=phe.av.clust$Case.Control+1)
legend("topright",legend=c("Case", "Control"),col=1:2, pch=15)
dev.off()

pdf("plots/clust3_endo.pdf", width=7)
plot.cluster.colors(beta.av.clust[,phe.av.clust$Tissue5=="Endometrium"],
                    colors=phe.av.clust$Case.Control[phe.av.clust$Tissue5=="Endometrium"]+1)
legend("topright",legend=c("Case", "Control"),col=1:2, pch=15)
dev.off()

pdf("plots/clust3_fat.pdf", width=7)
plot.cluster.colors(beta.av.clust[,phe.av.clust$Tissue5=="Fat"],
                    colors=phe.av.clust$Case.Control[phe.av.clust$Tissue5=="Fat"]+1)
legend("topright",legend=c("Case", "Control"),col=1:2, pch=15)
dev.off()

pdf("plots/clust3_ov.pdf", width=7)
plot.cluster.colors(beta.av.clust[,phe.av.clust$Tissue5=="Ovarian"],
                    colors=phe.av.clust$Case.Control[phe.av.clust$Tissue5=="Ovarian"]+1)
legend("topright",legend=c("Case", "Control"),col=1:2, pch=15)
dev.off()

pdf("plots/clust3_pn.pdf", width=7)
plot.cluster.colors(beta.av.clust[,phe.av.clust$Tissue5=="Peritoneal"],
                    colors=phe.av.clust$Case.Control[phe.av.clust$Tissue5=="Peritoneal"]+1)
legend("topright",legend=c("Case", "Control"),col=1:2, pch=15)
dev.off()

png("plots/pca3_endo.png")
pc<-predict(prcomp(t(na.omit(beta.av.clust[,phe.av.clust$Tissue5=="Endometrium"]))))
plot(pc[,1], pc[,2],
     col=phe.av.clust$Case.Control[phe.av.clust$Tissue5=="Endometrium"]+1,
     pch=20, cex=1.5, xlab="PC 1", ylab="PC 2")
legend("topright",legend=c("Case", "Control"),col=1:2, pch=15)
dev.off()

png("plots/pca3_fat.png")
pc<-predict(prcomp(t(na.omit(beta.av.clust[,phe.av.clust$Tissue5=="Fat"]))))
plot(pc[,1], pc[,2],
     col=phe.av.clust$Case.Control[phe.av.clust$Tissue5=="Fat"]+1,
     pch=20, cex=1.5, xlab="PC 1", ylab="PC 2")
dev.off()


################################################################################
## 16) Full (Non-Averaged) Clustering (Grant Figures)
################################################################################

phe.clust <- phe[phe$Tissue5 != "Endometriosis nodule" & phe$Tissue_Sample != "EX0059_X",]
beta.clust <- beta[,rownames(phe.clust)]

phe.clust$Tissue5 <- factor(phe.clust$Tissue5)
levels(phe.clust$Tissue5) <- c("Ovarian", "Peritoneal", "Endometrium", "Fat")


pdf("plots/clust250714.pdf", width=14)
plot.cluster.colors(beta.clust, colors=cols[phe.clust$Tissue5])   # Dendrogram for grant date 25-07-14
dev.off()
