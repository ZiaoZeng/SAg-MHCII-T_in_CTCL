suppressMessages({library(data.table);library(ggplot2);library(viridisLite);library(scales)})
OUTDIR<-"/mnt/data/zz/projects/20260720_P37_subclone"
STIM<-"SEA"; PICK_TP<-"72h"; DET_CAP<-60
FILL_LIM<-c(-0.5,5)                                       # ⭐ 原为 c(-0.5,5)，改为与另两张一致

genes<-c("TNFRSF4","TNFRSF18","IL2RA","HLA-DRA","HLA-DRB1",
         "PDCD1","CTLA4","LAG3","TIGIT")

meta<-fread(file.path(OUTDIR,"P37_metadata_ALL.csv"))
D<-meta[treatment==STIM & timepoint==PICK_TP & gene %in% genes]
cat("缺失:",paste(setdiff(genes,unique(D$gene)),collapse=", "),"\n")
D[,det_cap:=pmin(detect_rate,DET_CAP)]                    # ⭐ 检出率封顶

w<-dcast(D,gene~subclone,value.var="logFC")
m<-as.matrix(w[,.(A,B,C)]); rownames(m)<-w$gene
ord<-rownames(m)[hclust(dist(m))$order]
D[,gene:=factor(gene,levels=ord)]
D[,subclone:=factor(subclone,levels=c("C","B","A"))]      # A 在最上
cat("logFC 范围:",round(range(D$logFC),2),"\n")
cat("超出色阶上限的点数:",sum(D$logFC>FILL_LIM[2]),"\n")   # ⭐ 检查被 squish 压平了多少
if(sum(D$logFC>FILL_LIM[2])>0)
  print(D[logFC>FILL_LIM[2],.(gene,subclone,logFC)][order(-logFC)])

g<-ggplot(D,aes(gene,subclone,size=det_cap,fill=logFC))+
  geom_point(shape=21,stroke=0.3,colour="grey30")+
  scale_fill_gradientn(colours=inferno(256),limits=FILL_LIM,oob=squish,
                       name=expression("log"[2]*"FC"))+
  scale_size(range=c(0.8,6),limits=c(0,DET_CAP),breaks=c(10,20,40,60),
             labels=c("10","20","40","\u226560"),name="% detected")+
  guides(fill=guide_colourbar(order=1,barheight=unit(1.8,"cm"),barwidth=unit(6,"pt")),
         size=guide_legend(order=2,ncol=1))+
  labs(x=NULL,y=NULL,title=paste0("Costimulation & checkpoints (SEA ",PICK_TP,")"))+
  theme_classic(base_size=10)+
  theme(axis.line=element_line(linewidth=0.3,colour="black"),
        axis.ticks=element_line(linewidth=0.3,colour="black"),
        axis.text.x=element_text(size=8,face="italic",colour="black",angle=45,hjust=1),
        axis.text.y=element_text(size=11,face="bold",colour="black"),
        plot.title=element_text(size=10,face="bold"),
        legend.box.spacing=unit(2,"pt"),legend.text=element_text(size=7),
        legend.title=element_text(size=8),
        plot.margin=margin(4,4,4,4))
ggsave(file.path(OUTDIR,paste0("P37_costim_checkpoint_dotplot_",PICK_TP,".pdf")),
       g,width=0.24*length(unique(D$gene))+1.7,height=1.7,device=cairo_pdf)
print(dcast(D,gene~subclone,value.var="logFC"))
cat("存:",file.path(OUTDIR,paste0("P37_costim_checkpoint_dotplot_",PICK_TP,".pdf")),"\n")