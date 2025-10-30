

# Get some descriptive statistics on methylation levels across phases (and between phases for endometrium):
# 	(1) what the overall methylation patterns per tissue across phases:	
		
# 		- % CpG sites highly unmethylated (beta<0.2)
# 			- Any difference in cases vs. controls?
# 		- % CpG sites highly methylated (beta>0.8)
# 			- Any difference in cases vs. controls?
# 	(2) Differences in the methylation patterns in endometrium between proliferative and secretory phases:
# 		- N CpG sites that are differentially methylated between proliferative and secretory phases
# 				- breakdown to hypomethylated and hypermethylated proportions 
# 		- Check whether the differentially methylated sites are within or outside CpG islands?
# 		- What are the top differentially methylated probes between proliferative vs secretory.
# 			(- Check whether overlaps with Guidice results?)
# 		(- Any differential methylation between cases and controls within proliferative phase? — sample size could be very small)
# 		(- Any differential methylation between cases and controls within secretory phase? — sample size could be very small)
		
		
### what the overall methylation patterns per tissue across phases:	

load("data/beta.RData")

phe <- read.table("data/pheno.txt", header=T,sep="\t",as.is=T)
rownames(phe) <- phe$Sample.ID
newphase <-read.csv("data/phe_newphase.csv", as.is=T)
rownames(newphase) <- newphase$Patient.ID
phe$newphase <- as.factor(newphase[phe$Subject,"Menstrual.phase.c"])
phe$Cycle.phase <- newphase[phe$Subject,"Cycle.phase"]

phe<-phe[colnames(beta),]

cols<-rainbow(24)



endo.beta <- beta[,phe$Code %in% "E"]
endo.phe <-  phe[phe$Code %in% "E",]

fat.beta <- beta[,phe$Code %in% "F"]
fat.phe <-  phe[phe$Code %in% "F",]

disease.beta <- beta[,phe$Code %in% "X"]
disease.phe <-  phe[phe$Code %in% "X",]



## pie chart


all.slices <- c(sum(unlist(beta) < 0.3, na.rm=T), sum(unlist(beta) > 0.3 & unlist(beta) < 0.7,na.rm=T), sum(unlist(beta) > 0.7, na.rm=T)) 
endo.slices <- c(sum(unlist(endo.beta) < 0.3, na.rm=T), sum(unlist(endo.beta) > 0.3 & unlist(endo.beta) < 0.7,na.rm=T), sum(unlist(endo.beta) > 0.7, na.rm=T)) 
fat.slices <- c(sum(unlist(fat.beta) < 0.3, na.rm=T), sum(unlist(fat.beta) > 0.3 & unlist(fat.beta) < 0.7,na.rm=T), sum(unlist(fat.beta) > 0.7, na.rm=T)) 
disease.slices <- c(sum(unlist(disease.beta) < 0.3, na.rm=T), sum(unlist(disease.beta) > 0.3 & unlist(disease.beta) < 0.7,na.rm=T), sum(unlist(disease.beta) > 0.7, na.rm=T)) 


pdf("plots/pie_all.pdf", width=21,height=14)
par(mfrow=c(2,2))

lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(all.slices/sum(all.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(all.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="All")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(endo.slices/sum(endo.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(endo.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Endometrium")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(fat.slices/sum(fat.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(fat.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Fat")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(disease.slices/sum(disease.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(disease.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Disease")
dev.off()


######################## using row averages


all.beta.rowav <- apply(beta,1,mean,na.rm=T)
endo.beta.rowav <- apply(endo.beta,1,mean,na.rm=T)
fat.beta.rowav <- apply(fat.beta,1,mean,na.rm=T)
disease.beta.rowav <- apply(disease.beta,1,mean,na.rm=T)


all.slices <- c(sum(beta.rowav < 0.3, na.rm=T), sum(beta.rowav > 0.3 & beta.rowav < 0.7,na.rm=T), sum(beta.rowav > 0.7, na.rm=T)) 
endo.slices <- c(sum(endo.beta.rowav < 0.3, na.rm=T), sum(endo.beta.rowav > 0.3 & endo.beta.rowav < 0.7,na.rm=T), sum(endo.beta.rowav > 0.7, na.rm=T)) 
fat.slices <- c(sum(fat.beta.rowav < 0.3, na.rm=T), sum(fat.beta.rowav > 0.3 & fat.beta.rowav < 0.7,na.rm=T), sum(fat.beta.rowav > 0.7, na.rm=T)) 
disease.slices <- c(sum(disease.beta.rowav < 0.3, na.rm=T), sum(disease.beta.rowav > 0.3 & disease.beta.rowav < 0.7,na.rm=T), sum(disease.beta.rowav > 0.7, na.rm=T)) 


pdf("plots/pie_all_av.pdf", width=21,height=14)
par(mfrow=c(2,2))

lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(all.slices/sum(all.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(all.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="All")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(endo.slices/sum(endo.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(endo.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Endometrium")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(fat.slices/sum(fat.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(fat.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Fat")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(disease.slices/sum(disease.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(disease.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Disease")
dev.off()


###mensphase case / control

fol.beta <- endo.beta[,endo.phe$newphase %in% "Follicular"]
sec.beta <-  endo.beta[,endo.phe$newphase %in% "Secretory"]
case.beta <- endo.beta[,endo.phe$"Case.Control" %in% 1]
ctrl.beta <- endo.beta[,endo.phe$"Case.Control" %in% 0]


fol.slices <- c(sum(unlist(fol.beta) < 0.3, na.rm=T), sum(unlist(fol.beta) > 0.3 & unlist(fol.beta) < 0.7,na.rm=T), sum(unlist(fol.beta) > 0.7, na.rm=T)) 
sec.slices <- c(sum(unlist(sec.beta) < 0.3, na.rm=T), sum(unlist(sec.beta) > 0.3 & unlist(sec.beta) < 0.7,na.rm=T), sum(unlist(sec.beta) > 0.7, na.rm=T)) 
case.slices <- c(sum(unlist(case.beta) < 0.3, na.rm=T), sum(unlist(case.beta) > 0.3 & unlist(case.beta) < 0.7,na.rm=T), sum(unlist(case.beta) > 0.7, na.rm=T)) 
ctrl.slices <- c(sum(unlist(ctrl.beta) < 0.3, na.rm=T), sum(unlist(ctrl.beta) > 0.3 & unlist(ctrl.beta) < 0.7,na.rm=T), sum(unlist(ctrl.beta) > 0.7, na.rm=T)) 



pdf("plots/pie_endo_menscc.pdf", width=21,height=14)
par(mfrow=c(2,2))

lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(fol.slices/sum(fol.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(fol.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Follicular")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(sec.slices/sum(sec.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(sec.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Secretory")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(case.slices/sum(case.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(case.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Cases")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(ctrl.slices/sum(ctrl.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(ctrl.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Controls")
dev.off()


######################## using row averages


fol.beta.rowav <- apply(fol.beta,1,mean,na.rm=T)
sec.beta.rowav <- apply(sec.beta,1,mean,na.rm=T)
case.beta.rowav <- apply(case.beta,1,mean,na.rm=T)
ctrl.beta.rowav <- apply(ctrl.beta,1,mean,na.rm=T)



fol.slices <- c(sum(fol.beta.rowav < 0.3, na.rm=T), sum(fol.beta.rowav > 0.3 & fol.beta.rowav < 0.7,na.rm=T), sum(fol.beta.rowav > 0.7, na.rm=T)) 
sec.slices <- c(sum(sec.beta.rowav < 0.3, na.rm=T), sum(sec.beta.rowav > 0.3 & sec.beta.rowav < 0.7,na.rm=T), sum(sec.beta.rowav > 0.7, na.rm=T)) 
case.slices <- c(sum(case.beta.rowav < 0.3, na.rm=T), sum(case.beta.rowav > 0.3 & case.beta.rowav < 0.7,na.rm=T), sum(case.beta.rowav > 0.7, na.rm=T)) 
ctrl.slices <- c(sum(ctrl.beta.rowav < 0.3, na.rm=T), sum(ctrl.beta.rowav > 0.3 & ctrl.beta.rowav < 0.7,na.rm=T), sum(ctrl.beta.rowav > 0.7, na.rm=T)) 

pdf("plots/pie_endo_menscc_av.pdf", width=21,height=14)
par(mfrow=c(2,2))

lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(fol.slices/sum(fol.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(fol.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Follicular")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(sec.slices/sum(sec.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(sec.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Secretory")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(case.slices/sum(case.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(case.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Cases")
  	
lbls <- c("Hypo", "Intermediate", "Hyper")
pct <- round(ctrl.slices/sum(ctrl.slices)*100)
lbls <- paste(lbls, pct) # add percents to labels 
lbls <- paste(lbls,"%",sep="") # ad % to labels 
pie(ctrl.slices,labels = lbls, col=rainbow(length(lbls)),
  	main="Controls")
dev.off()

##################################

# (2) Differences in the methylation patterns in endometrium between proliferative and secretory phases:
# 		- N CpG sites that are differentially methylated between proliferative and secretory phases
# 				- breakdown to hypomethylated and hypermethylated proportions 
# 		- Check whether the differentially methylated sites are within or outside CpG islands?
# 		- What are the top differentially methylated probes between proliferative vs secretory.
# 			(- Check whether overlaps with Guidice results?)
# 		(- Any differential methylation between cases and controls within proliferative phase? — sample size could be very small)
# 		(- Any differential methylation between cases and controls within secretory phase? — sample size could be very small)
		
		
##################################

source("scripts/utils/FitLmPar.R")
source("scripts/utils/ctrlpca.R")
source("scripts/utils/qq.grid.R")
require(foreach)

samples <- !(endo.phe$newphase %in% "Menstrual")

require(doMC)
registerDoMC(cores=8)

p.endo.mens <- foreach(i=1:nrow(endo.beta),.combine=c) %dopar% {
  if(i%%1000)print(i)
  test <-try(summary(lm(endo.beta[i,samples]~factor(as.character(endo.phe$newphase[samples]))))$coefficients[2,4])
  ifelse(!inherits(test,"try-error"),test,NA)
}
png("plots/qq_endo_mens.png")
qq.ci(as.numeric(p.endo.mens))
dev.off()

p.endo.cc <- foreach(i=1:nrow(endo.beta),.combine=c) %dopar% {
  if(i%%1000==0)print(i)
  test <-try(summary(lm(endo.beta[i,samples]~factor(as.character(endo.phe$"Case.Control"[samples]))))$coefficients[2,4])
  ifelse(!inherits(test,"try-error"),test,NA)
}




p.endo.cc <- FitLmPar(endo.beta[,samples], "factor(as.character(endo.phe$"Case.Control"[samples]))", cores=8)

png("plots/qq_endo_cc.png")
qq.ci(as.numeric(p.endo.cc[,4]))
dev.off()
####### adjusting for ctrl Probes
load("data/RGset.RData")

ctrlpc <- CtrlProbePC(RGset)
ctrlpc <- ctrlpc[endo.phe$Array.ID[samples],]

p.endo.cc.cp2 <- FitLmPar(endo.beta[,samples], 'factor(as.character(endo.phe$"Case.Control"[samples])) + ctrlpc[,1] + ctrlpc[,2]', cores=8)

png("plots/qq_endo_cc_cp2.png")
qq.ci(as.numeric(p.endo.cc.cp2[,4]))
dev.off()

require(gap)

p.endo.cc.r <- gcontrol2(p.endo.cc[,4])

p.endo.cc.gc <- pchisq(p.endo.cc.r$y/p.endo.cc.r$lambda,df=1,lower.tail = FALSE)

png("plots/qq_endo_cc_gc.png")
qq.ci(as.numeric(p.endo.cc.gc))
dev.off()

png("plots/qq_endo_cc_gc.png")
dev.off()

p.endo.mens <- foreach(i=1:nrow(endo.beta),.combine=c) %dopar% {
  if(i%%1000)print(i)
  test <-try(summary(lm(endo.beta[i,samples]~as.numeric(endo.phe$"Cycle.phase"[samples]))))$coefficients[2,4])
  ifelse(!inherits(test,"try-error"),test,NA)
}
png("plots/qq_endo_mens.png")
qq.ci(as.numeric(p.endo.mens))
dev.off()



mainPC <- predict(prcomp(t(na.omit(endo.beta))))

p.endo.cc.mp2 <- FitLmPar(endo.beta[,samples], 'factor(as.character(endo.phe$"Case.Control"[samples])) + mainPC[samples,1] + mainPC[samples,2]', cores=8, inorder=F)

test<-ResidualAdjust(endo.beta[1:100,samples], 'ctrlpc[,1] + ctrlpc[,2]', cores=1)
