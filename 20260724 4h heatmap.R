suppressMessages({library(data.table);library(ComplexHeatmap);library(circlize);library(grid)})
OUTDIR<-"/mnt/data/zz/projects/20260720_P37_subclone"
STIM<-"SEA"; PICK_TP<-"4h"                 # ⭐ 改这里换时间点
DETECT_MIN<-5; LFC_X<-1.5

meta<-fread(file.path(OUTDIR,"P37_metadata_ALL.csv"))
D<-meta[treatment==STIM & timepoint==PICK_TP]

sets<-lapply(c("A","B","C"),function(k)
  D[subclone==k & detect_rate>DETECT_MIN & logFC>LFC_X, gene])
names(sets)<-c("A","B","C")
sel<-unique(unlist(sets))
if(!length(sel)) stop("该时间点无基因通过门槛")
memb<-sapply(sel,function(g) paste0(c("A","B","C")[sapply(sets,function(s)g %in% s)],collapse=""))
cat("并集 =",length(sel),"\n"); print(table(memb))

w<-dcast(D[gene %in% sel], gene ~ subclone, value.var="logFC")
mat<-as.matrix(w[,.(A,B,C)]); rownames(mat)<-w$gene
mat<-mat[sel,,drop=FALSE]
split<-droplevels(factor(memb[rownames(mat)],
                         levels=c("A","AB","ABC","AC","B","BC","C")))

col_fun<-colorRamp2(c(-1,0,1.5,3),c("#2166AC","#F7F7F7","#EF8A62","#B2182B"))

pdf(file.path(OUTDIR,paste0("P37_venn_heatmap_",PICK_TP,".pdf")),
    width=3.6,height=0.14*nrow(mat)+2)
ht<-Heatmap(mat,name="log2FC",col=col_fun,
            row_split=split, cluster_row_slices=FALSE,
            cluster_rows=TRUE, cluster_columns=FALSE, show_row_dend=FALSE,
            row_title_gp=gpar(fontsize=9,fontface="bold"), row_title_rot=0,
            row_names_gp=gpar(fontsize=7,fontface="italic"),
            column_names_gp=gpar(fontsize=11,fontface="bold"),
            column_names_rot=0, column_names_centered=TRUE,
            rect_gp=gpar(col="white",lwd=0.4), row_gap=unit(1.5,"mm"),
            column_title=paste0("SEA ",PICK_TP,"  (n=",nrow(mat),")"),
            column_title_gp=gpar(fontsize=11,fontface="bold"),
            heatmap_legend_param=list(at=c(-1,0,1.5,3),legend_height=unit(2.6,"cm")))
draw(ht)
dev.off()
cat("存:",file.path(OUTDIR,paste0("P37_venn_heatmap_",PICK_TP,".pdf")),"\n")