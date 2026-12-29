#!/usr/bin/env Rscript
# ============================================================================
# Figure 5 — subclonal structure of the malignant clone and the
#            subclonal response to direct superantigen stimulation.
#
# Each panel below runs inside its own local() block, so the panels can be
# run as one script without their variables colliding. Run from this
# directory, or source the file; SCRIPT_DIR resolves the shared files.
# ============================================================================

SCRIPT_DIR <- local({
  a <- grep("^--file=", commandArgs(FALSE), value = TRUE)
  if (length(a)) dirname(normalizePath(sub("^--file=", "", a[1]))) else getwd()
})


# ----------------------------------------------------------------------------
# 5A, 5B  Subclone UMAP and TCR usage
# ----------------------------------------------------------------------------
local({
  suppressMessages({library(SingleCellExperiment);library(SummarizedExperiment);library(ggplot2)})
  if(!requireNamespace("ggrastr",quietly=TRUE)) install.packages("ggrastr")
  library(ggrastr)

  base <- "/mnt/data/zz/multisce"
  patients <- c("ZZ_P21","ZZ_P39","ZZ_P15","ZZ_P37")
  outdir <- "/mnt/data/zz/projects/umap_subclone"; dir.create(outdir, showWarnings=FALSE)

  warm <- c("Malignant.A"="#D7263D","Malignant.B"="#F46036","Malignant.C"="#E86A92",
            "Malignant.D"="#A31621","Malignant.E"="#7A1F2B","Malignant"="#D7263D")
  cool <- c("CD4+ T-cells"="#3B6BA5","CD8+ T-cells"="#5BC0BE","B-cells"="#6A4C93",
            "NK cells"="#2A9D8F","Myeloid cells"="#8D99AE","Dying cells"="#B8C4D0",
            "Unknown"="#DADADA")
  pal <- c(warm, cool)

  get_singlet <- function(cd){
    if("doublet" %in% colnames(cd)) return(cd$doublet %in% FALSE)
    if("scDblFinder.class" %in% colnames(cd)) return(as.character(cd$scDblFinder.class)=="singlet")
    rep(TRUE, nrow(cd))
  }

  make_umap <- function(p){
    um <- readRDS(file.path(base,p,"reducedDim/scvi_umap.rds"))
    cd <- as.data.frame(readRDS(file.path(base,p,"coldata.rds")))
    common <- intersect(rownames(um), rownames(cd))
    um <- um[common,,drop=FALSE]; cd <- cd[common,,drop=FALSE]
    sg <- get_singlet(cd)
    um <- um[sg,,drop=FALSE]; cd <- cd[sg,,drop=FALSE]
  
    df <- data.frame(UMAP1=um[,1], UMAP2=um[,2],
                     ct=as.character(cd$celltype.2), stringsAsFactors=FALSE)
    df$ct[is.na(df$ct)] <- "Unknown"
    miss <- setdiff(unique(df$ct), names(pal))
    usepal <- if(length(miss)) c(pal, setNames(rep("#CCCCCC",length(miss)),miss)) else pal
  
    df$is_mal <- grepl("^Malignant", df$ct)
    df <- df[order(df$is_mal),]                     # malignant 最上层
    df$ct <- factor(df$ct, levels=c(sort(unique(df$ct[!df$is_mal])),
                                    sort(unique(df$ct[df$is_mal]))))
    g <- ggplot(df, aes(UMAP1,UMAP2,color=ct))+
      rasterise(geom_point(size=0.45, alpha=0.9, stroke=0), dpi=150)+  # ⭐ dpi降到150, 点大不透明
      scale_color_manual(values=usepal, name="celltype.2")+
      theme_classic(base_size=12)+ theme(aspect.ratio=1)+ ggtitle(p)+  # 所有病人面板统一为正方形
      guides(color=guide_legend(override.aes=list(size=3,alpha=1)))
    fn <- file.path(outdir,paste0(p,"_umap_subclone.pdf"))
    ggsave(fn, g, width=7,height=6)
    cat("[",p,"] singlet ",nrow(df),"  PDF ",round(file.size(fn)/1024)," KB\n",sep="")
    g
  }

  plots <- lapply(patients, make_umap)

  if(requireNamespace("patchwork",quietly=TRUE)){
    library(patchwork)
    comb <- (plots[[1]]|plots[[2]])/(plots[[3]]|plots[[4]])
    fn <- file.path(outdir,"ALL4_umap_subclone.pdf")
    ggsave(fn, comb, width=14,height=12)
    cat("ALL4 PDF ",round(file.size(fn)/1024)," KB\n",sep="")
  }
})


# ----------------------------------------------------------------------------
# 5C  Subclonal copy-number aberrations
# ----------------------------------------------------------------------------
local({
  suppressMessages({library(data.table); library(numbat); library(ggplot2); library(patchwork)})
  if(!requireNamespace("ggrastr",quietly=TRUE)) install.packages("ggrastr")
  library(ggrastr)

  base <- "/mnt/data/zz/multisce"
  patients <- c("ZZ_P21","ZZ_P39","ZZ_P15","ZZ_P37")
  outdir <- "/mnt/data/zz/projects/numbat_bulk_plots"; dir.create(outdir, showWarnings=FALSE)

  for(p in patients){
    f <- file.path(base,p,"metadata/numbat_bulk.tsv.gz")
    if(!file.exists(f)){ cat("[",p,"] 无文件\n",sep=""); next }
    d <- fread(f); d$CHROM <- as.integer(d$CHROM)
    subs <- sort(unique(d$sample))
  
    # 每个 subclone 单独画 + 单独栅格化点层
    panels <- lapply(subs, function(s){
      di <- d[d$sample==s, ]
      gi <- plot_bulks(di, genome="hg38")
      rasterise(gi, layers="Point", dpi=100)      # 逐格压点
    })
    g <- wrap_plots(panels, ncol=1)               # 竖着拼
  
    fn <- file.path(outdir, paste0(p,"_numbat_bulk.pdf"))
    suppressWarnings(ggsave(fn, g, width=11, height=2.4*length(subs)+0.8, limitsize=FALSE))
    cat("[",p,"] ",length(subs)," subclone  ",round(file.size(fn)/1024)," KB\n",sep="")
  }
  cat("存到:",outdir,"\n")
})


# ----------------------------------------------------------------------------
# 5D  Subclonal response
# ----------------------------------------------------------------------------
local({
  suppressMessages({library(SingleCellExperiment);library(SummarizedExperiment)
    library(data.table);library(ggplot2)})
  base<-"/mnt/data/zz/multisce"; outdir<-"/mnt/data/zz/projects/subclone_DE_SEA"
  subs<-c(A="Malignant.A",B="Malignant.B",C="Malignant.C")

  tabs<-lapply(names(subs),function(k){
    d<-fread(file.path(outdir,paste0("P37_",subs[k],"_SEA_vs_PBS_shrunk.csv")))
    data.table(gene=d$gene, lfc=d$log2FoldChange, bm=d$baseMean)|>
      setNames(c("gene",paste0(c("lfc","bm"),".",k)))})
  m<-Reduce(function(a,b)merge(a,b,by="gene"),tabs)
  m<-m[bm.A>20&bm.B>20&bm.C>20]
  m[,div:=pmax(lfc.A,lfc.B,lfc.C)-pmin(lfc.A,lfc.B,lfc.C)]
  m[,mn:=pmin(abs(lfc.A),abs(lfc.B),abs(lfc.C))]
  m[,ss:=(lfc.A>0&lfc.B>0&lfc.C>0)|(lfc.A<0&lfc.B<0&lfc.C<0)]

  core<-head(m[ss&mn>0.5][order(-mn),gene],6)               # 保守核心
  core<-core[!grepl("^(AL|AC|AP|LINC)|\\.[0-9]+$",core)]    # 去 linc
  divg<-head(m[order(-div),gene],14)                        # 分歧最大
  genes<-unique(c(core,divg))
  lfcmat<-as.data.frame(m[match(genes,m$gene),.(gene,A=lfc.A,B=lfc.B,C=lfc.C)])

  # SEA 细胞 %positive —— 列名用 A/B/C, 索引也用 A/B/C
  sce<-readRDS(file.path(base,"ZZ_P37/sce/CB_RNA.rds"))
  colData(sce)<-readRDS(file.path(base,"ZZ_P37/coldata.rds"))
  keep<-as.character(sce$Malignant)=="Malignant"&sce$doublet%in%FALSE&
    as.character(sce$celltype.2)%in%subs&sce$Treatment=="SEA"
  sce<-sce[genes,keep]; sc<-as.character(sce$celltype.2)
  cts<-as.matrix(assay(sce,"counts"))
  pct<-sapply(names(subs),function(k) rowMeans(cts[,sc==subs[k],drop=FALSE]>0)*100)  # 列名 A/B/C

  long<-do.call(rbind,lapply(names(subs),function(k)
    data.frame(gene=genes, subclone=subs[k],
               lfc=lfcmat[match(genes,lfcmat$gene),k],
               pct=pct[genes,k])))                          # ⭐ 用 k 索引, 修好了
  long$gene<-factor(long$gene,levels=genes)
  long$subclone<-factor(long$subclone,levels=rev(subs))
  long$grp<-ifelse(long$gene%in%core,"conserved core","subclone-divergent")
  long$lfc<-pmax(pmin(long$lfc,2),-2)

  g <- ggplot(long, aes(gene, subclone, size=pct, fill=lfc)) +
    # 使用 shape=21，color控制描边颜色，stroke控制描边粗细
    geom_point(shape=21, color="black", stroke=0.6) +
    facet_grid(~grp, scales="free_x", space="free_x") +
    # 换用发散型色板，中心点设为0，范围与前面的pmax/pmin一致(-2到2)
    scale_fill_gradient2(low="#2166ac", mid="white", high="#b2182b", midpoint=0,
                         limits=c(-2,2), oob=scales::squish,
                         name="SEA vs PBS\nlog2FC") +
    scale_size(range=c(0,9), limits=c(0,100), name="% positive (SEA)") +
    # internal P37 is the paper's CTCL21, see paper_ids.R. Printing "P37" here
    # is not just opaque: the paper also has a CTCL21, and it is a different
    # patient from internal P21, so the internal number must never reach a panel.
    labs(x=NULL, y=NULL, title="CTCL21 subclone SEA response (5 timepoints as replicates)") +
    theme_bw(base_size=12) +
    theme(axis.text.x=element_text(angle=45, hjust=1, face="italic"),
          panel.grid.minor=element_blank(), 
          strip.text=element_text(face="bold"))
  ggsave(file.path(outdir,"P37_subclone_DotPlot_3row.pdf"),g,width=11,height=3)
  cat("存:",file.path(outdir,"P37_subclone_DotPlot_3row.pdf"),"\n")
  cat("core:",paste(core,collapse=", "),"\n")
  cat("divergent:",paste(divg,collapse=", "),"\n")
})
