# ============================================================
# ADT metadata: 所有蛋白 × subclone × treatment × timepoint
# raw_count / CPM / CLR / Mean_log1p / detect_rate / logFC / dCLR / Delta
# ============================================================
suppressMessages({library(SingleCellExperiment);library(SummarizedExperiment)
  library(scuttle);library(data.table)})
base<-"/mnt/data/zz/multisce"
OUTDIR<-"/mnt/data/zz/projects/20260720_P37_subclone/ADT"
dir.create(OUTDIR,recursive=TRUE,showWarnings=FALSE)
subs<-c(A="Malignant.A",B="Malignant.B",C="Malignant.C")
tps<-c("2h","4h","24h","72h","144h")
TREATS<-c("SEA","SEB","TSST")
MIN_CELLS<-10; MIN_PBS<-100; PSEUDO<-20

adt<-readRDS(file.path(base,"ZZ_P37/sce/CB_ADT.rds"))
colData(adt)<-readRDS(file.path(base,"ZZ_P37/coldata.rds"))
keep<-as.character(adt$Malignant)=="Malignant"&adt$doublet%in%FALSE&
  as.character(adt$celltype.2)%in%subs&adt$Treatment%in%c("PBS",TREATS)
adt<-adt[,keep]
adt$sub<-names(subs)[match(as.character(adt$celltype.2),subs)]
adt$tr<-as.character(adt$Treatment); adt$tp<-as.character(adt$Time)

cts<-as.matrix(assay(adt,"counts"))
rownames(cts)<-sub("^ADT_","",rownames(cts))
prots<-rownames(cts)
cat("蛋白数:",length(prots)," 细胞数:",ncol(cts),"\n")

L<-log1p(cts)                                       # ⭐ 细胞层 log1p
clr_cell<-apply(cts,2,function(x){l<-log1p(x); l-mean(l)})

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
pbs_map<-build_pbs(adt,MIN_PBS)

cat("\n=== PBS 基线细胞数 ===\n")
for(k in names(subs)) for(t in tps){
  n<-length(pbs_map[[paste(k,t,sep="__")]]); raw<-sum(adt$sub==k&adt$tr=="PBS"&adt$tp==t)
  cat(sprintf("  %s %s: PBS=%d%s\n",k,t,n,if(n>raw)sprintf(" (合并,原%d)",raw)else""))
}

grp_stats<-function(idx){
  if(length(idx)<MIN_CELLS) return(NULL)
  s<-rowSums(cts[,idx,drop=FALSE])
  list(raw=s, cpm=s/sum(s)*1e6,
       clr=rowMeans(clr_cell[,idx,drop=FALSE]),
       log1p=rowMeans(L[,idx,drop=FALSE]),          # ⭐ Mean_log1p
       det=rowMeans(cts[,idx,drop=FALSE]>0)*100, n=length(idx))
}
pbs_stats<-list()
for(k in names(subs)) for(t in tps)
  pbs_stats[[paste(k,t)]]<-grp_stats(pbs_map[[paste(k,t,sep="__")]])

basemean_k<-function(k){
  cl<-list()
  for(tt in TREATS) for(t in tps){ i<-which(adt$sub==k&adt$tr==tt&adt$tp==t)
  if(length(i)>=MIN_CELLS){s<-rowSums(cts[,i,drop=FALSE]);cl[[paste(tt,t)]]<-s/sum(s)*1e6} }
  pa<-unique(unlist(pbs_map[grep(paste0("^",k,"__"),names(pbs_map))]))
  sp<-rowSums(cts[,pa,drop=FALSE]); cl[["PBS"]]<-sp/sum(sp)*1e6
  rowMeans(do.call(cbind,cl))
}
BM<-sapply(names(subs),basemean_k)

rows<-list()
for(k in names(subs)) for(tt in TREATS) for(t in tps){
  i<-which(adt$sub==k&adt$tr==tt&adt$tp==t)
  st<-grp_stats(i); pb<-pbs_stats[[paste(k,t)]]
  if(is.null(st)||is.null(pb)) next
  rows[[paste(k,tt,t)]]<-data.table(
    protein=prots, subclone=k, treatment=tt, timepoint=t,
    raw_count=st$raw, CPM=round(st$cpm,2), CLR=round(st$clr,3),
    Mean_log1p=round(st$log1p,3),                        # ⭐
    detect_rate=round(st$det,1),
    CPM_PBS=round(pb$cpm,2), CLR_PBS=round(pb$clr,3),
    Mean_log1p_PBS=round(pb$log1p,3),                    # ⭐
    detect_PBS=round(pb$det,1),
    logFC=round(log2(st$cpm+PSEUDO)-log2(pb$cpm+PSEUDO),3),
    dCLR=round(st$clr-pb$clr,3),
    Delta=round(st$log1p-pb$log1p,3),                    # ⭐ Mean_log1p - PBS_Expr
    baseMean=round(BM[,k],2), n_cells=st$n, n_PBS=pb$n)
}
meta<-rbindlist(rows)
fwrite(meta,file.path(OUTDIR,"P37_ADT_metadata_ALL.csv"))
cat("\n=== ADT metadata ===\n行数:",nrow(meta),"\n")
cat("列:",paste(names(meta),collapse=", "),"\n")
cat("Mean_log1p 范围:",round(range(meta$Mean_log1p),2),
    " | Delta 范围:",round(range(meta$Delta),2),"\n")
cat("存:",file.path(OUTDIR,"P37_ADT_metadata_ALL.csv"),"\n")
print(head(meta,6))
cat("\n--- 蛋白名前 40 ---\n"); print(head(prots,40))