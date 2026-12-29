# 7. PPAR-alpha reference: animal-level liver-specific knockout and its littermate control.
# Frozen 2-column platform extract is rebuilt by prepare_annotation.R when necessary.
stopifnot(file.exists(inp("GPL10787_map.tsv.gz")))
mapP=read.delim(inp('GPL10787_map.tsv.gz'),quote="",comment.char="",check.names=FALSE)
getarray=function(id){
 x=getlines(paste0(id,".gz"))
 x1=x[grep("^!Sample_characteristics_ch1",x)]
 charcat=function(label)sub(paste0("^",label,": "),"",gsub('"','',strsplit(x1[grepl(paste0('"',label,": "),x1,fixed=TRUE)],"\t")[[1]][-1]))
 m=data.frame(id=geo(paste0(id,".gz"),"Sample_geo_accession"),title=geo(paste0(id,".gz"),"Sample_title"),genotype=charcat("genotype"),drug=charcat("treatment"))
 mat=as.matrix(read.delim(text=x[(which(x=="!series_matrix_table_begin")+1):(which(x=="!series_matrix_table_end")-1)],row.names=1))
 stopifnot(all(m$id==colnames(mat)))
 list(m=m,mat=mat)
}
pdat=getarray("GSE73298")
pm=pdat$m;print(table(pm$genotype,pm$drug));saveT(pm,"10_PPAR_design")
psym=mapP$GENE_SYMBOL[match(rownames(pdat$mat),mapP$ID)]
yes=!is.na(psym)&grepl("^[A-Za-z0-9_.-]+$",psym)&psym!="---"&apply(pdat$mat,1,function(x)all(is.finite(x)))
pa=avereps(pdat$mat[yes,],ID=psym[yes])
ppmodel=function(prefix){
 i=pm$genotype%in%paste0(prefix,c("WT","KO"))
 g=factor(paste0(sub(paste0("^",prefix),"",pm$genotype[i]),ifelse(pm$drug[i]=="vehicle","V","F")),levels=c("WTV","WTF","KOV","KOF"))
 Z=model.matrix(~0+g);colnames(Z)=levels(g)
 kk=makeContrasts(wt=WTF-WTV,ko=KOF-KOV,dep=(WTF-WTV)-(KOF-KOV),levels=Z)
 fit=eBayes(contrasts.fit(lmFit(pa[,i],Z),kk),trend=TRUE,robust=TRUE)
 tab=data.frame(gene=rownames(pa),fit$coefficients,wtQ=p.adjust(fit$p.value[,1],"BH"),depQ=p.adjust(fit$p.value[,3],"BH"))
 list(tab=tab,arr=pa[,i],Z=Z,K=kk)
}
pp=ppmodel("L");whole=ppmodel("")
saveT(pp$tab,"11_liver_specific");saveT(whole$tab,"12_whole_body")
Pgenes=c("Ppara","Acox1","Ehhadh","Acaa1a","Acaa1b","Cyp4a14","Pex11a","Cpt1a","Hmgcs2","Eci1","Acot1","Cyp7a1")
print(subset(pp$tab,gene%in%Pgenes),digits=3)
psig=function(fc=1){u=pp$tab;pass=u$wtQ<.05 & u$depQ<.05
 list(P_up=u$gene[pass & u$wt>=fc & u$dep>=fc],P_down=u$gene[pass & u$wt<= -fc & u$dep<= -fc])}
makeSets=function(fc=1)c(psig(fc),setNames(signature(fc),c("F_up","F_down")))
S=makeSets()
print(lengths(S));print(sapply(S,function(u)sum(u%in%rownames(o$expr))))
print(sapply(S,function(u)sapply(S,function(v)length(intersect(u,v)))))
saveT(data.frame(gene=unlist(S,use.names=FALSE),set=rep(names(S),lengths(S))),"13_all_signatures")
# Fixed signature directions, 12 tests on the primary cohort. Independent benchmark family of 8 tests.
C4=function(se=S,r=.01){
 tmp=cam(o$voom,o$X,o$K,se,"GSE104914",r)
 tmp$q=p.adjust(tmp$p,"BH")
 tmp
}
cc=C4();print(cc,digits=3)
bench=rbind(cam(whole$arr,whole$Z,whole$K[,c("wt","dep")],S[1:2],"WT-KO",.01),cam(arr,X,K,S[3:4],"FGF",.01))
bench$q=p.adjust(bench$p,"BH");print(bench,digits=3)
saveT(bench,"14_reference_checks")
SC=do.call(rbind,lapply(c("main","cut05","rho05","estimate","nonoverlap"),function(rule){
 sets=if(rule=="cut05")makeSets(.5) else S
 if(rule=="nonoverlap"){f=table(unlist(S));sets=lapply(S,setdiff,names(f)[f>1])}
 res=C4(sets,switch(rule,rho05=.05,estimate=NA_real_,.01))
 data.frame(rule,res)
}))
saveT(SC,"15_set_tests")
print(subset(SC,contrast=="WD"),digits=3)

