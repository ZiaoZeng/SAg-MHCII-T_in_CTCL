# ============================================================
# STEP 1: 全信息 metadata (所有基因 × subclone × treatment × timepoint)
# 每格: raw_count(pseudobulk) + CPM + detect_rate + logFC(vs PBS)
# logFC 用 log2(CPM+20) pseudocount + pooled PBS baseline (<100借相邻)
# 后续所有图从这个文件取数
# ============================================================
suppressMessages({library(SingleCellExperiment);library(SummarizedExperiment)
  library(scuttle);library(data.table)})
base<-"/mnt/data/zz/multisce"
OUTDIR<-"/mnt/data/zz/projects/20260720_P37_subclone"    # ⭐ 要改路径改这里
dir.create(OUTDIR,recursive=TRUE,showWarnings=FALSE)
subs<-c(A="Malignant.A",B="Malignant.B",C="Malignant.C")
tps<-c("2h","4h","24h","72h","144h")
TREATS<-c("SEA","SEB","TSST")                      # direct=SEA, indirect=SEB/TSST
MIN_CELLS<-10; MIN_PBS<-100; PSEUDO<-20

sce<-readRDS(file.path(base,"ZZ_P37/sce/CB_RNA.rds"))
colData(sce)<-readRDS(file.path(base,"ZZ_P37/coldata.rds"))
keep<-as.character(sce$Malignant)=="Malignant"&sce$doublet%in%FALSE&
  as.character(sce$celltype.2)%in%subs&sce$Treatment%in%c("PBS",TREATS)
sce<-sce[,keep]
sce$sub<-names(subs)[match(as.character(sce$celltype.2),subs)]
sce$tr<-as.character(sce$Treatment);sce$tp<-as.character(sce$Time)
cts<-assay(sce,"counts"); genes<-rownames(cts)

# ---- PBS 合并基线 (<100 借相邻, 只借 PBS) ----
build_pbs<-function(sce,MIN_PBS){ bmap<-list()
for(k in unique(sce$sub)){ pidx<-lapply(tps,function(t)which(sce$sub==k&sce$tr=="PBS"&sce$tp==t))
names(pidx)<-tps; nc<-sapply(pidx,length)
for(ti in seq_along(tps)){ t<-tps[ti]
if(nc[ti]>=MIN_PBS){bmap[[paste(k,t,sep="__")]]<-pidx[[t]]}
else{used<-pidx[[t]];r<-1
while(length(used)<MIN_PBS&&r<length(tps)){for(d in c(-1,1)){j<-ti+d*r
if(j>=1&&j<=length(tps))used<-c(used,pidx[[tps[j]]])};r<-r+1}
bmap[[paste(k,t,sep="__")]]<-unique(used)} } }
bmap }
pbs_map<-build_pbs(sce,MIN_PBS)

cat("=== PBS 基线细胞数 ===\n")
for(k in names(subs)) for(t in tps){
  n<-length(pbs_map[[paste(k,t,sep="__")]]);raw<-sum(sce$sub==k&sce$tr=="PBS"&sce$tp==t)
  cat(sprintf("  %s %s: PBS=%d%s\n",k,t,n,if(n>raw)sprintf(" (合并,原%d)",raw)else""))
}

# ---- pseudobulk 工具 ----
grp_stats<-function(idx){  # 返回 raw sum, cpm, detect%
  if(length(idx)<MIN_CELLS) return(NULL)
  s<-rowSums(cts[,idx,drop=FALSE])
  list(raw=s, cpm=s/sum(s)*1e6, det=rowMeans(cts[,idx,drop=FALSE]>0)*100, n=length(idx))
}
# PBS 基线 (每 subclone×tp)
pbs_stats<-list()
for(k in names(subs)) for(t in tps)
  pbs_stats[[paste(k,t)]]<-grp_stats(pbs_map[[paste(k,t,sep="__")]])
# baseMean (每 subclone: 所有 SEA/SEB/TSST 各tp + PBS合并)
basemean_k<-function(k){
  cl<-list()
  for(tt in TREATS) for(t in tps){ i<-which(sce$sub==k&sce$tr==tt&sce$tp==t)
  if(length(i)>=MIN_CELLS){s<-rowSums(cts[,i,drop=FALSE]);cl[[paste(tt,t)]]<-s/sum(s)*1e6} }
  pa<-unique(unlist(pbs_map[grep(paste0("^",k,"__"),names(pbs_map))]))
  sp<-rowSums(cts[,pa,drop=FALSE]);cl[["PBS"]]<-sp/sum(sp)*1e6
  rowMeans(do.call(cbind,cl))
}
BM<-sapply(names(subs),basemean_k)

# ---- 主循环: 每 gene×subclone×treatment×timepoint ----
rows<-list()
for(k in names(subs)) for(tt in TREATS) for(t in tps){
  iT<-which(sce$sub==k&sce$tr==tt&sce$tp==t)
  st<-grp_stats(iT); pb<-pbs_stats[[paste(k,t)]]
  if(is.null(st)||is.null(pb)) next
  lfc<-log2(st$cpm+PSEUDO)-log2(pb$cpm+PSEUDO)     # ⭐ pseudocount logFC
  rows[[paste(k,tt,t)]]<-data.table(
    gene=genes, subclone=k, treatment=tt, timepoint=t,
    raw_count=st$raw, CPM=round(st$cpm,2), detect_rate=round(st$det,1),
    CPM_PBS=round(pb$cpm,2), detect_PBS=round(pb$det,1),
    logFC=round(lfc,3), baseMean=round(BM[,k],2),
    n_cells=st$n, n_PBS=pb$n)
}
meta<-rbindlist(rows)
fwrite(meta,file.path(OUTDIR,"P37_metadata_ALL.csv"))
cat("\n=== metadata 生成 ===\n")
cat("行数:",nrow(meta)," (gene×subclone×treatment×timepoint)\n")
cat("基因数:",length(genes)," subclone:3  treatment:",length(TREATS)," timepoint:5\n")
cat("列:",paste(names(meta),collapse=", "),"\n")
cat("存:",file.path(OUTDIR,"P37_metadata_ALL.csv"),"\n")
print(head(meta,6))