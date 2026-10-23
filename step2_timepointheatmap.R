suppressMessages({library(data.table);library(ComplexHeatmap);library(circlize);library(grid)})
OUTDIR<-"/mnt/data/zz/projects/20260720_P37_subclone"
dir.create(OUTDIR,recursive=TRUE,showWarnings=FALSE)
tps<-c("2h","4h","24h","72h","144h")
STIM<-"SEA"                          # direct
BASEMEAN_MIN<-20; DETECT_MIN<-3; LFC_MIN<-1.5; MAX_GENES<-30

meta<-fread(file.path(OUTDIR,"P37_metadata_ALL.csv"))
# 若 metadata 在别处, 改这行路径:
if(!nrow(meta)) meta<-fread("/mnt/data/zz/projects/subclone_logFC/P37_metadata_ALL.csv")

M<-meta[treatment==STIM]

pick_genes<-function(t){
  d<-M[timepoint==t]
  w<-dcast(d, gene ~ subclone, value.var=c("logFC","detect_rate","baseMean"))
  # dcast 生成的列名是 logFC_A / detect_rate_A / baseMean_A ...
  need<-c("logFC_A","logFC_B","logFC_C")
  if(!all(need %in% names(w))) return(NULL)
  w<-w[complete.cases(w[,..need])]
  lf <-as.matrix(w[,.(logFC_A,logFC_B,logFC_C)]); rownames(lf)<-w$gene
  det<-as.matrix(w[,.(detect_rate_A,detect_rate_B,detect_rate_C)])
  bm <-as.matrix(w[,.(baseMean_A,baseMean_B,baseMean_C)])
  top_i<-max.col(lf,ties.method="first")
  top_lfc<-lf[cbind(1:nrow(lf),top_i)]
  top_det<-det[cbind(1:nrow(det),top_i)]
  top_bm <-bm[cbind(1:nrow(bm),top_i)]
  keep<-top_bm>BASEMEAN_MIN & top_det>DETECT_MIN & top_lfc>LFC_MIN
  lf<-lf[keep,,drop=FALSE]
  if(nrow(lf)==0) return(NULL)
  diff<-apply(lf,1,max)-apply(lf,1,min)
  lf[order(diff,decreasing=TRUE)[1:min(MAX_GENES,nrow(lf))],,drop=FALSE]
}

col_fun<-colorRamp2(c(-1,0,1.5,4),c("#2166AC","#F7F7F7","#F4A582","#B2182B"))  # -1到4
pdf(file.path(OUTDIR,"P37_SEA_subclone_heatmaps_bytimepoint.pdf"),width=4,height=6)
for(t in tps){
  mat<-pick_genes(t)
  if(is.null(mat)){grid.newpage();grid.text(paste0(t,": 无满足基因"));next}
  colnames(mat)<-c("A","B","C")
  ht<-Heatmap(mat, name="log2FC", col=col_fun,
              column_title=paste0("SEA ",t,"  (n=",nrow(mat),")"),
              column_title_gp=gpar(fontsize=12,fontface="bold"),
              cluster_rows=TRUE, cluster_columns=FALSE,          # 基因聚类, subclone 固定 A/B/C
              show_row_dend=FALSE,
              row_names_gp=gpar(fontsize=8,fontface="italic"),
              column_names_gp=gpar(fontsize=11,fontface="bold"),
              column_names_rot=0, column_names_centered=TRUE,
              rect_gp=gpar(col="white",lwd=0.5),
              heatmap_legend_param=list(at=c(-1,0,1.5,4),legend_height=unit(3,"cm")))
  draw(ht)
  cat(sprintf("[%s] %d genes\n",t,nrow(mat)))
}
dev.off()
cat("存:",file.path(OUTDIR,"P37_SEA_subclone_heatmaps_bytimepoint.pdf"),"\n")