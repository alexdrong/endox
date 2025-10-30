#### ANNOTATION ENRICHMENT

library(foreach)
library(IRanges)
library(GenomicRanges)
library(biomaRt)
library(doMC)
library(RColorBrewer)

registerDoMC(cores=8)


sciNotation <- function(x, digits = 1) {
        if (length(x) > 1) {
                          return(append(sciNotation(x[1]), sciNotation(x[-1])))
                        }
                  if (!x) return(0)
                  exponent <- floor(log10(x))
                  ##base <- sprintf("%.1f",x / 10^exponent)
              base <- formatC( round( x / 10^exponent, digits ), format='f', digits=digits )
              as.expression(substitute(base %*% 10^exponent,
                                list(base = base, exponent = exponent)))
      }

##make priceanno
load("data/anno.RData")

hits <- as.character(read.table("hits.187.cg.txt")[,1])
meta.markers <- read.table("data/meta.markers", as.is=T)$V1

price <- read.table("data/priceanno.txt",header=T, sep="\t")
rownames(price) <- price$ID
price <- price[rownames(anno), ]
anno <- cbind(anno,price)
head(anno)

consequence=rep(NA,length(anno$UCSC_RefGene_Group))
for(i in 1:length(anno$UCSC_RefGene_Group)) {
              names=strsplit(anno$UCSC_RefGene_Group[i], split=";")
                                            name = try(paste(unique(unlist(names)), collapse=';'), silent=TRUE)
                                            consequence[i]=name
            }
anno$UCSC_RefGene_Group_Single=consequence
anno$Type <- paste(anno$"Infinium_Design_Type",anno$"Color_Channel")

dim(anno)
anno <- anno[meta.markers,]
dim(anno)

head(anno)
anno$TSS1500 <- regexpr("TSS1500",anno$UCSC_RefGene_Group_Single)!=-1
anno$TSS200 <- regexpr("TSS200",anno$UCSC_RefGene_Group_Single)!=-1
anno$"5'UTR"<- regexpr("5'UTR",anno$UCSC_RefGene_Group_Single)!=-1
anno$"1stExon" <- regexpr("1stExon",anno$UCSC_RefGene_Group_Single)!=-1
anno$"Body" <- regexpr("Body",anno$UCSC_RefGene_Group_Single)!=-1
anno$"3'UTR" <- regexpr("3'UTR",anno$UCSC_RefGene_Group_Single)!=-1

dim(anno)

features <- c("TSS1500","TSS200", "5'UTR", "1stExon", "Body", "3'UTR")




pdf("plots/barplot.grps.161214.pdf",,width=10,height=8)
par(mar=c(8.1,5.1,3.1,2.1))
##par(mar=c(8.1,5.1,4.1,2.1))
p.vals <- foreach(x=features, .combine=c) %do% {
    ##anno[,x] <- factor(anno[,x])
    ##p.vals <- foreach(y=levels(anno[,x]), .combine=c) %do% {
      p <- fisher.test(factor(anno[,x]), anno$IlmnID %in% hits)$p.value
          print(paste(x,p))
          p
    }
  p.vals <- signif(p.vals,3)
    #names(p.vals) <- levels(anno[,x])
  m1<- foreach(x=features, .combine=c) %do% sum(anno[,x])/nrow(anno)
  m2<- foreach(x=features, .combine=c) %do% sum(anno[hits,x])/length(hits)
  r<-rbind(m1,m2) * 100
  l.cols <- ncol(r)*2
  l.cols <- ifelse(l.cols < 3,4,l.cols)
  cols <- brewer.pal(l.cols,"Paired")[5:6]
  ##pdf(paste("barplot.",x,".pdf", sep=""))
  ##b<-barplot(r,col=cols,names.arg=paste("p=",p.vals),beside=T, main=x, ylim=c(0,max(r)+0.1),las=2)
  #legend("top",names(p.vals),col=cols[seq(1,length(cols),by=2)],pch=15)
  ##text(x=b,y=r,labels=paste(round(r,2)*100,"%",sep=""),cex=1.25,pos=3)
  ##text(x=b,y=-0.005,labels=paste("p=",p.vals),cex=1.25,pos=3)
  ##dev.off()
  b<-barplot(r,col=cols,names.arg=features,beside=T, main="Relation to Genes", ylim=c(0,75),las=2,xlim=c(0,22), ylab="",width=1.2,cex.axis=2, cex.main=2.5,cex.lab=2,cex.names=2,axes=F)
axis(side = 2, at = seq(0,70,10), labels = paste0(seq(0,70,10), "%",sep=""), cex.axis = 2, las=1)
  ##legend("top",names(p.vals),col=cols[seq(1,length(cols),by=2)],pch=15)
  ##text(x=b,y=r,labels=paste(round(r,2)*100,"%",sep=""),cex=1.25,pos=3)
  xpos <- b[seq(2,length(b),by=2)]
  ypos <- apply(r,2,max)
  text(x=xpos,y=ypos,labels=sciNotation(p.vals,2),cex=1.75,pos=3)
dev.off()

