suppressMessages({library(data.table);library(ggplot2);library(viridisLite);library(scales)})
OUTDIR<-"/mnt/data/zz/projects/20260720_P37_subclone/ADT"
STIM<-"SEA"; PICK_TP<-"72h"
prots<-c("CD25","CD69","CD70","CD194","CD71","CD7","CD44","CD27",
         "CD223","CD62L","CD45RO","CD28","CD52")
meta<-fread(file.path(OUTDIR,"P37_ADT_metadata_ALL.csv"))
D<-meta[treatment==STIM & timepoint==PICK_TP & protein %in% prots]
D[,det_cap:=detect_rate]
w<-dcast(D,protein~subclone,value.var="Delta")
m<-as.matrix(w[,.(A,B,C)]); rownames(m)<-w$protein
ord<-rownames(m)[hclust(dist(m))$order]
D[,protein:=factor(protein,levels=ord)]
D[,subclone:=factor(subclone,levels=c("C","B","A"))]
cat("Delta 范围:",round(range(D$Delta),2),"\n")
cat("detect_rate 范围:",round(range(D$det_cap),1),"\n")
g<-ggplot(D,aes(protein,subclone,size=det_cap,fill=Delta))+
  geom_point(shape=21,stroke=0.25,colour="grey35")+
  scale_fill_viridis_c(option="viridis",limits=c(0,1.5),oob=squish,
                       labels=NULL,name=expression(Delta*" log1p"))+
  scale_size(range=c(0.8,5),limits=c(35,100),
             breaks=c(40,60,80,100),name="% detected")+
  guides(fill=guide_colourbar(order=1,barheight=unit(1.5,"cm"),barwidth=unit(5,"pt"),
                              theme=theme(legend.ticks=element_blank())),
         size=guide_legend(order=2,ncol=1))+
  labs(x=NULL,y=NULL,title=paste0("Surface protein response (SEA ",PICK_TP,")"))+
  theme_classic(base_size=9)+
  theme(axis.line=element_line(linewidth=0.25,colour="black"),
        axis.ticks=element_line(linewidth=0.25,colour="black"),
        axis.text.x=element_text(size=7.5,colour="black",angle=45,hjust=1),
        axis.text.y=element_text(size=9,face="bold",colour="black"),
        plot.title=element_text(size=9,face="bold"),
        legend.box.spacing=unit(1,"pt"),legend.spacing.y=unit(1,"pt"),
        legend.text=element_text(size=6.5),legend.title=element_text(size=7),
        legend.key.height=unit(8,"pt"),
        plot.margin=margin(3,3,3,3))
ggsave(file.path(OUTDIR,paste0("P37_ADT_dotplot_",PICK_TP,".pdf")),
       g,width=0.20*length(unique(D$protein))+1,height=5,device=cairo_pdf)
cat("存:",file.path(OUTDIR,paste0("P37_ADT_dotplot_",PICK_TP,".pdf")),"\n")