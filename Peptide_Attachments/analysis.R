# Run Rscript analysis.R in this folder. Setup instructions in README.txt.
options(stringsAsFactors=FALSE,timeout=300)
if(.Platform$OS.type=="windows")suppressWarnings(try(Sys.setlocale("LC_CTYPE","Chinese (Simplified)_China.utf8"),silent=TRUE))
# Check the bundled data and offline packages before any model or installation.
source("verify.R",encoding="UTF-8")
source("setup.R",encoding="UTF-8")
suppressPackageStartupMessages(library(edgeR))
dir.create("tables",showWarnings=FALSE); dir.create("figures",showWarnings=FALSE)
saveT=function(x,name)write.csv(x,file.path("tables",paste0(name,".csv")),row.names=FALSE,na="")
inp=function(f)file.path("data",f)
getlines=function(f){con=gzfile(inp(f),"rt");on.exit(close(con));readLines(con,warn=FALSE)}
geo=function(f,key){x=getlines(f);z=x[startsWith(x,paste0("!",key,"\t"))];stopifnot(length(z)==1);gsub('"','',strsplit(z,"\t")[[1]][-1])}
# 1. Map SRA run IDs to GEO sample IDs, never rely on column order.
m=read.delim(inp("r3meta.gz"),quote="",comment.char="",check.names=FALSE)
qc=read.delim(inp("qc.gz"),quote="",comment.char="",check.names=FALSE)
a=read.delim(inp("r3.gz"),skip=2,row.names=1,check.names=FALSE)
m=m[match(colnames(a),m$external_id),];qc=qc[match(colnames(a),qc$external_id),]
gse=geo("design.gz","Sample_geo_accession")
stopifnot(ncol(a)==24,all(is.finite(as.matrix(a))),min(a)>=0,!anyDuplicated(m$sample_name),
 setequal(gse,m$sample_name),all(m$external_id==qc$external_id),all(m$study=="SRP119938"),
 all(geo("design.gz","Sample_title")[match(m$sample_name,gse)]==m$sample_title))
p=do.call(rbind,strsplit(m$sample_title,"_"))
meta=data.frame(GSM=m$sample_name,SRR=m$external_id,Title=m$sample_title,Tissue=p[,2],
 Diet=p[,1],Arm=sub("[0-9]+$","",p[,3]),Rep=substr(p[,3],nchar(p[,3]),nchar(p[,3])),
 readlen=qc$star.average_mapped_length,aligned=qc$star.all_mapped_reads)
meta$group=with(meta,paste(Diet,Arm,sep="_"))
meta$short=paste0(ifelse(meta$Diet=="CHD","C","W"),ifelse(meta$Arm=="Control","V","P"),meta$Rep)
stopifnot(all(table(meta$Tissue,meta$group)==3),all(meta$readlen>0))
# recount3 gene sums are base coverage. Estimate read counts with the STAR mean mapped length.
raw=round(sweep(as.matrix(a),2,meta$readlen,"/"));meta$counts=colSums(raw)
gt=getlines("M023.gtf.gz");gt=gt[!startsWith(gt,"#")]
id=sub('.*gene_id "([^"]+)".*','\\1',gt)
nm=sub('.*gene_name "([^"]+)".*','\\1',gt)
stopifnot(!anyDuplicated(id),all(rownames(raw)%in%id))
sy=nm[match(rownames(raw),id)]
ok=!(is.na(sy)|sy==""|duplicated(sy)|duplicated(sy,fromLast=TRUE))
raw=raw[ok,];rownames(raw)=sy[ok]
cat("Coverage rows, unambiguous symbols:",length(sy),nrow(raw),"\n")
print(summary(meta[,7:9]))
# 2. Per tissue, one linear model on 12 libraries. WD is HFD in GEO.
glist=c("CHD_Control","CHD_Treatment","HFD_Control","HFD_Treatment")
stopifnot(all(table(meta$Tissue,factor(meta$group,levels=glist))==3))
threshold=.05
fitprep=function(tis,drop=NULL,method="TMM"){
 i=which(meta$Tissue==tis & !meta$GSM%in%drop)
 g=factor(meta$group[i],levels=glist)
 X=model.matrix(~0+g);colnames(X)=c("CV","CP","WV","WP")
 K=makeContrasts(CHD=CP-CV,WD=WP-WV,DxP=(WP-WV)-(CP-CV),levels=X)
 v=DGEList(raw[,i]); sel=filterByExpr(v,group=g)
 v=if("normLibSizes" %in% getNamespaceExports("edgeR"))normLibSizes(v[sel,,keep.lib.sizes=FALSE],method=method) else calcNormFactors(v[sel,,keep.lib.sizes=FALSE],method=method)
 w=voom(v,design=X,plot=FALSE)
 fit=eBayes(contrasts.fit(lmFit(w,X),K),robust=TRUE)
 tt=lapply(colnames(K),function(z){
  df=topTable(fit,coef=z,n=Inf,sort.by="none",confint=TRUE)
  data.frame(gene=rownames(df),tissue=tis,contrast=z,df,row.names=NULL)})
 names(tt)=colnames(K)
 list(expr=w$E,tab=tt,fit=fit,X=X,K=K,voom=w,idx=i,norm=v$samples$norm.factors)
}
tissues=c("ileum","liver")
Fset=setNames(lapply(tissues,fitprep),tissues)
TS=do.call(rbind,lapply(Fset,function(o)do.call(rbind,o$tab)))
saveT(TS,"01_all_genes")
counttab=as.data.frame(with(TS,table(tissue,contrast,direction=ifelse(adj.P.Val>=.05,"NS",ifelse(logFC>0,"Up","Down")))))
saveT(counttab,"06_summary")
A=list(ileum=c("Nr1h4","Fgf15","Fabp6","Slc51a","Slc51b","Slc10a2","Abcc2","Abcc3","Abcg5","Abcg8","Npc1l1"),
 liver=c("Cyp7a1","Cyp8b1","Cyp27a1","Cyp7b1","Nr0b2","Fgfr4","Klb","Abcb11","Abcg5","Abcg8","Hmgcr","Sqle","Srebf1","Fasn","Acaca","Scd1"))
markers=do.call(rbind,lapply(tissues,function(tis)subset(TS,tissue==tis & gene%in%A[[tis]])))
saveT(markers,"02_markers")
for(t in tissues){
 o=Fset[[t]];ix=o$idx;meta$norm[ix]=o$norm
 # PCA on the 500 most variable genes, separately in each tissue, without scaling.
 sel=head(order(apply(o$expr,1,var),decreasing=TRUE),500)
 pc=prcomp(t(o$expr[sel,]),scale.=FALSE)
 meta$PC1[ix]=pc$x[,1];meta$PC2[ix]=pc$x[,2]
 meta$var1[ix]=100*pc$sdev[1]^2/sum(pc$sdev^2);meta$var2[ix]=100*pc$sdev[2]^2/sum(pc$sdev^2)
 meta$detected[ix]=colSums(raw[,ix]>=10)
 saveT(data.frame(gene=rownames(o$expr),o$expr),paste0("logCPM_",t))
}
saveT(meta,"03_QC")
print(with(TS,table(tissue,contrast,adj.P.Val<.05)))
print(subset(markers,gene%in%c("Cyp7a1","Fgf15","Nr1h4","Hmgcr","Slc10a2","Abcg5","Fasn","Nr0b2"))[,c(1:4,8,9)],digits=3)

# 3. External perturbation A: author-supplied edgeR results for FGF19, no imputed individual values.
H=read.delim(inp("GSE158359.gz"),check.names=FALSE)
stopifnot(identical(sub(" #.*","",geo("design2.gz","Sample_title")),rep(c("Vehicle","FGF19"),each=3)))
cat("FGF19 rows",nrow(H),"\n")
H=H[complete.cases(H[,c("symbol","FDR","logFC")]) & !duplicated(H$symbol)&!duplicated(H$symbol,fromLast=TRUE)&H$symbol!="",]
stopifnot(sum(H$symbol=="Cyp7a1")==1,H$logFC[H$symbol=="Cyp7a1"]<0)
# Independent hormone response signatures; no peptide data used in selection.
signature=function(fc=1){
 list(induced=H$symbol[H$logFC>=fc&H$FDR<.05],repressed=H$symbol[H$logFC<= -fc&H$FDR<.05])
}
sig=signature();print(lengths(sig))
saveT(data.frame(gene=unlist(sig,use.names=FALSE),set=rep(names(sig),lengths(sig))),"04_FGF19_sets")
# 4. External perturbation B: MAS5 array signals, average log2(+1) across probes that map uniquely to a gene.
a2=getlines("GSE29426.gz"); start=which(a2=="!series_matrix_table_begin")
ma=as.matrix(read.delim(text=a2[(start+1):(which(a2=="!series_matrix_table_end")-1)],row.names=1))
g=geo("GSE29426.gz","Sample_title")
stopifnot(identical(geo("GSE29426.gz","Sample_geo_accession"),colnames(ma)),
 identical(sub(", [12]$","",g),rep(c("WT, Vehicle","WT, FGF15","WT, FGF19"),each=2)),min(ma)>=0)
gl=getlines("GPL8321.annot.gz");gl=gl[grepl("^[0-9]+.*_at\t",gl)]
pr=sub("\t.*","",gl);symb=sub("^[^\t]*\t[^\t]*\t([^\t]*).*","\\1",gl)
map=symb[match(rownames(ma),pr)];pass=!is.na(map)&grepl("^[A-Za-z0-9_.-]+$",map)&map!="---"
arr=avereps(log2(ma[pass,,drop=FALSE]+1),ID=map[pass])
X=model.matrix(~0+factor(rep(1:3,each=2)));colnames(X)=c("Control","A15","A19")
K=makeContrasts(FGF15=A15-Control,FGF19=A19-Control,levels=X)
af=eBayes(contrasts.fit(lmFit(arr,X),K),trend=TRUE,robust=TRUE)
print(dim(arr));print(af$coefficients["Cyp7a1",])
saveT(data.frame(gene=rownames(arr),arr,af$coefficients),"05_microarray")
# 5. Competitive CAMERA tests for fixed external signatures. Primary family: 4 sets x 3 contrasts (reference_sets.R).
# Report reference comparisons on their own platform; don't pool logFCs or animal counts.
o=Fset$liver
cam=function(dat,X,K,sets,source,ic=.01){
 ix=ids2indices(sets,rownames(dat))
 do.call(rbind,lapply(colnames(K),function(j){
  ca=camera(dat,ix,design=X,contrast=K[,j],inter.gene.cor=ic,sort=FALSE)
  data.frame(source,contrast=j,set=rownames(ca),n=ca$NGenes,dir=ca$Direction,p=ca$PValue)
 }))
}
join=Reduce(intersect,list(H$symbol,rownames(arr),rownames(o$expr)))
cross=data.frame(gene=join,ref19=H$logFC[match(join,H$symbol)],Fgf15=af$coefficients[join,1],Fgf19=af$coefficients[join,2],o$fit$coefficients[join,],row.names=NULL)
saveT(cross,"07_cross_study")
print(round(cor(cross[,-1],method="spearman"),3))
print(cross[cross$gene%in%A$liver,],digits=2)
# 6. Direction audit against the original four GEO DESeq2 result tables (not new replicates).
rf=read.delim(inp("refGene.txt.gz"),header=FALSE,quote="",comment.char="",colClasses=ifelse(1:16%in%c(2,13),"character","NULL"))
rf=unique(rf);names(rf)=c("acc","gene")
rf=rf[!(duplicated(rf$acc)|duplicated(rf$acc,fromLast=TRUE)),]
audit=list();am=list()
for(tis in tissues)for(ct in c("CHD","WD")){
 f=paste0("GSE104914_",if(tis=="liver")"Liver" else "Ileum","_",if(ct=="WD")"HFD" else "CHD","_peptide.csv.gz")
 dd=read.csv(inp(f));dd$gene=rf$gene[match(dd[,1],rf$acc)]
 dd=dd[is.finite(dd$log2FoldChange)&!is.na(dd$gene)&is.finite(dd$baseMean),]
 dd=dd[order(-dd$baseMean,dd[,1]),];dd=dd[!duplicated(dd$gene),]
 de=Fset[[tis]]$tab[[ct]]
 b=merge(de,dd[,c("gene","log2FoldChange","padj")],by="gene")
 audit[[f]]=data.frame(file=f,n=nrow(b),rho=cor(b$logFC,b$log2FoldChange,method="spearman"))
 am[[f]]=subset(b,gene%in%A[[tis]])
}
print(do.call(rbind,audit));saveT(do.call(rbind,audit),"08_orientation")
saveT(do.call(rbind,am),"09_orientation_nodes")

source("reference_sets.R",encoding="UTF-8")

source("checks.R",encoding="UTF-8")
source("nutrition.R",encoding="UTF-8")
source("pathways.R",encoding="UTF-8")
source("panels.R",encoding="UTF-8")
source("charts.R",encoding="UTF-8")
source("audit_metadata.R",encoding="UTF-8")
source("validate.R",encoding="UTF-8")

