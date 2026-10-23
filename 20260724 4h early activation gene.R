suppressMessages({library(data.table);library(ggplot2);library(viridisLite);library(scales)})
OUTDIR<-"/mnt/data/zz/projects/20260720_P37_subclone"
STIM<-"SEA"; PICK_TP<-"4h"; DET_CAP<-60
FILL_LIM<-c(-0.5,3)

genes<-c("JUNB","SOCS3","SOCS1","CD69","TNFSF9","DOK5","LTA","BIRC3","RELB","PIM3",
         "DUSP2","SGK1","PDE4B","IL2RA","HDAC9","PCED1B","PDK1","TAF4B","PIM1",
         "DUSP5","IER3","AHR","TNFSF8","MYC")

meta<-fread(file.path(OUTDIR,"P37_metadata_ALL.csv"))
D<-meta[treatment==STIM & timepoint==PICK_TP & gene %in% genes]
cat("缺失:",paste(setdiff(genes,unique(D$gene)),collapse=", "),"\n")
D[,det_cap:=pmin(detect_rate,DET_CAP)]                    # 检出率封顶

w<-dcast(D,gene~subclone,value.var="logFC")
m<-as.matrix(w[,.(A,B,C)]); rownames(m)<-w$gene
ord<-rownames(m)[hclust(dist(m))$order]
D[,gene:=factor(gene,levels=rev(ord))]
D[,subclone:=factor(subclone,levels=c("A","B","C"))]
cat("logFC 范围:",round(range(D$logFC),2),"\n")
cat("超出色阶上限被压平的点数:",sum(D$logFC>FILL_LIM[2]),"\n")

g<-ggplot(D,aes(subclone,gene,size=det_cap,fill=logFC))+
  geom_point(shape=21,stroke=0.3,colour="grey30")+
  scale_fill_gradientn(colours=inferno(256),limits=FILL_LIM,oob=squish,
                       labels=NULL,name=expression("log"[2]*"FC"))+
  scale_size(range=c(0.8,6),limits=c(0,DET_CAP),breaks=c(10,20,40,60),
             labels=c("10","20","40","\u226560"),name="% detected")+
  guides(fill=guide_colourbar(order=1,barheight=unit(2,"cm"),barwidth=unit(6,"pt"),
                              theme=theme(legend.ticks=element_blank())),
         size=guide_legend(order=2,ncol=1))+
  labs(x=NULL,y=NULL,title=paste0("Early activation genes (SEA ",PICK_TP,")"))+
  theme_classic(base_size=10)+
  theme(axis.line=element_line(linewidth=0.3,colour="black"),
        axis.ticks=element_line(linewidth=0.3,colour="black"),
        axis.text.x=element_text(size=11,face="bold",colour="black"),
        axis.text.y=element_text(size=7.5,face="italic",colour="black"),
        plot.title=element_text(size=10,face="bold"),
        legend.box.spacing=unit(2,"pt"),legend.margin=margin(0,0,0,0),
        legend.text=element_text(size=7),legend.title=element_text(size=8),
        plot.margin=margin(4,4,4,4))
ggsave(file.path(OUTDIR,paste0("P37_earlyactivation_clustered_",PICK_TP,".pdf")),
       g,width=2,height=0.17*length(unique(D$gene))+1.1,device=cairo_pdf)
print(dcast(D,gene~subclone,value.var="logFC"))
cat("存:",file.path(OUTDIR,paste0("P37_earlyactivation_clustered_",PICK_TP,".pdf")),"\n")