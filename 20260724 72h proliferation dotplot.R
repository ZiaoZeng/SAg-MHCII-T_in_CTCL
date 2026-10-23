suppressMessages({library(data.table);library(ggplot2);library(viridisLite);library(scales)})
OUTDIR<-"/mnt/data/zz/projects/20260720_P37_subclone"
STIM<-"SEA"; PICK_TP<-"72h"
DET_CAP<-60                                               # 检出率封顶
FILL_LIM<-c(-0.5,3)                                       # log2FC 色阶

## ⭐ 基因排序方式，改这一个变量即可
##   "C"        = 按 C 的 log2FC 升序（最直观，推荐）
##   "C_desc"   = 按 C 的 log2FC 降序
##   "corr"     = row-scale + correlation distance + ward.D2（heatmap 标准聚类）
##   "block"    = 按"哪个 subclone 最高"分组，组内按极差降序
##   "spread"   = 方向 × 幅度，弱差异基因自动居中
##   "contrast" = 按 C - mean(A,B) 排序
##   "zscore"   = 行标准化后 hclust（欧氏 + complete）
##   "logfc"    = 原方式，logFC 原始值 hclust
##   "detect"   = 按 detect_rate 聚类
ORDER_BY<-"C"
SPREAD_MIN<-0.3                                           # "spread" 模式下判定为弱差异的阈值

genes<-c("MKI67","TOP2A","PCNA","CDK1","AURKA",
         "MCM2","MCM3","MCM4","MCM5","MCM6","MCM7",
         "TBX21","STAT1","STAT3","IRF4","PRDM1","BATF","BATF3","AHR","BIRC3","RELB")

meta<-fread(file.path(OUTDIR,"P37_metadata_ALL.csv"))
D<-meta[treatment==STIM & timepoint==PICK_TP & gene %in% genes]
cat("缺失:",paste(setdiff(genes,unique(D$gene)),collapse=", "),"\n")
D[,det_cap:=pmin(detect_rate,DET_CAP)]                    # 封顶；与 limits 对齐，不会丢点

## ---- 基因排序 ----
w<-dcast(D,gene~subclone,value.var="logFC")
m<-as.matrix(w[,.(A,B,C)]); rownames(m)<-w$gene
spread<-apply(m,1,function(x) max(x)-min(x))

if(ORDER_BY=="C"){
  ord<-rownames(m)[order(m[,"C"])]
  cat("排序方式: 按 C 的 log2FC 升序（左低 → 右高）\n")
  print(round(m[ord,],2))
  
} else if(ORDER_BY=="C_desc"){
  ord<-rownames(m)[order(-m[,"C"])]
  cat("排序方式: 按 C 的 log2FC 降序（左高 → 右低）\n")
  print(round(m[ord,],2))
  
} else if(ORDER_BY=="corr"){
  z<-t(scale(t(m))); z[is.na(z)]<-0                       # 行标准化：只看模式，不看幅度
  d<-as.dist(1-cor(t(z)))                                 # correlation distance
  d[is.na(d)]<-1
  ord<-rownames(z)[hclust(d,method="ward.D2")$order]
  cat("排序方式: row-scaled + correlation + ward.D2\n")
  print(round(m[ord,],2))
  
} else if(ORDER_BY=="block"){
  top<-colnames(m)[max.col(m,ties.method="first")]
  names(top)<-rownames(m)
  grp<-factor(top,levels=c("A","B","C"))
  ord<-rownames(m)[order(grp,-spread)]
  cat("排序方式: block (按最高 subclone 分组，组内按极差降序)\n")
  print(data.frame(top=top[ord],spread=round(spread[ord],2)))
  cat("各组基因数: "); print(table(grp))
  
} else if(ORDER_BY=="spread"){
  score<-m[,"C"]-rowMeans(m[,c("A","B"),drop=FALSE])
  score[spread<=SPREAD_MIN]<-0
  ord<-names(sort(score))
  cat("排序方式: spread (弱差异基因居中，阈值",SPREAD_MIN,")\n")
  print(data.frame(score=round(sort(score),2),
                   spread=round(spread[names(sort(score))],2)))
  cat("被判为弱差异的基因数:",sum(spread<=SPREAD_MIN),"/",nrow(m),"\n")
  
} else if(ORDER_BY=="contrast"){
  score<-m[,"C"]-rowMeans(m[,c("A","B"),drop=FALSE])
  ord<-names(sort(score))
  cat("排序方式: contrast (C - mean(A,B))\n"); print(round(sort(score),2))
  
} else if(ORDER_BY=="zscore"){
  z<-t(scale(t(m))); z[is.na(z)]<-0
  ord<-rownames(z)[hclust(dist(z))$order]
  cat("排序方式: z-score hclust\n")
  
} else if(ORDER_BY=="detect"){
  wd<-dcast(D,gene~subclone,value.var="detect_rate")
  md<-as.matrix(wd[,.(A,B,C)]); rownames(md)<-wd$gene
  md<-md[rownames(m),,drop=FALSE]
  ord<-rownames(md)[hclust(dist(md))$order]
  cat("排序方式: detect_rate hclust\n")
  
} else {
  ord<-rownames(m)[hclust(dist(m))$order]
  cat("排序方式: logFC hclust (原方式)\n")
}

D[,gene:=factor(gene,levels=ord)]
D[,subclone:=factor(subclone,levels=c("C","B","A"))]      # A 在最上面

cat("logFC 范围:",round(range(D$logFC),2),"\n")
cat("超出色阶上限被压平的点数:",sum(D$logFC>FILL_LIM[2]),"\n")
cat("detect_rate 原始范围:",round(range(D$detect_rate),1),"\n")
cat("被封顶到",DET_CAP,"的点数:",sum(D$detect_rate>=DET_CAP),"/",nrow(D),"（这些点大小相同）\n")
cat("各 subclone 平均 detect_rate:\n"); print(D[,round(mean(detect_rate),1),by=subclone])

g<-ggplot(D,aes(gene,subclone,size=det_cap,fill=logFC))+
  geom_point(shape=21,stroke=0.3,colour="grey30")+
  scale_fill_gradientn(colours=inferno(256),limits=FILL_LIM,oob=squish,
                       name=expression("log"[2]*"FC"))+
  scale_size(range=c(0.8,6),limits=c(0,DET_CAP),breaks=c(10,20,40,60),
             labels=c("10","20","40","\u226560"),name="% detected")+
  guides(fill=guide_colourbar(order=1,barheight=unit(1.8,"cm"),barwidth=unit(6,"pt")),
         size=guide_legend(order=2,ncol=1))+
  labs(x=NULL,y=NULL,title=paste0("Proliferation & TF programs (SEA ",PICK_TP,")"))+
  theme_classic(base_size=10)+
  theme(axis.line=element_line(linewidth=0.3,colour="black"),
        axis.ticks=element_line(linewidth=0.3,colour="black"),
        axis.text.x=element_text(size=8,face="italic",colour="black",angle=45,hjust=1),
        axis.text.y=element_text(size=11,face="bold",colour="black"),
        plot.title=element_text(size=10,face="bold"),
        legend.box.spacing=unit(2,"pt"),legend.text=element_text(size=7),
        legend.title=element_text(size=8),
        plot.margin=margin(4,4,4,4))
ggsave(file.path(OUTDIR,paste0("P37_prolif_TF_dotplot_",PICK_TP,"_",ORDER_BY,".pdf")),
       g,width=0.24*length(unique(D$gene))+1,height=1.5,device=cairo_pdf)

print(dcast(D,gene~subclone,value.var="logFC"))
cat("\n存:",file.path(OUTDIR,paste0("P37_prolif_TF_dotplot_",PICK_TP,"_",ORDER_BY,".pdf")),"\n")