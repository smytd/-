# Create figure-specific source data from saved study outputs, without any random values.
# All functions are local so these names do not replace the model objects in analysis.R.
build_panels=function(){
 dir.create("source_data",showWarnings=FALSE)
 tb=function(s)read.csv(file.path("tables",paste0(s,".csv")),check.names=FALSE)
 out=function(x,id){
  f=file.path("source_data",paste0(id,".csv"));write.csv(x,f,row.names=FALSE,na="")
 }
 a=tb("01_all_genes");qc=tb("03_QC");r=tb("08_orientation")
 out(qc,"1abc_samples")
 # Recreate the raw matched pairs underlying the four correlations in table 08.
 rf=read.delim("data/refGene.txt.gz",header=FALSE,quote="",comment.char="",colClasses=ifelse(1:16%in%c(2,13),"character","NULL"))
 rf=unique(rf);names(rf)=c("acc","gene")
 rf=rf[!(duplicated(rf$acc)|duplicated(rf$acc,fromLast=TRUE)),]
 pairs=lapply(seq_len(nrow(r)),function(i){
   f=r$file[i];tis=if(grepl("Ileum",f))"ileum" else "liver";ct=if(grepl("CHD",f))"CHD" else "WD"
   dd=read.csv(file.path("data",f));dd$gene=rf$gene[match(dd[,1],rf$acc)]
   dd=dd[is.finite(dd$log2FoldChange)&!is.na(dd$gene)&is.finite(dd$baseMean),]
   dd=dd[order(-dd$baseMean,dd[,1]),];dd=dd[!duplicated(dd$gene),]
   b=merge(a[a$tissue==tis&a$contrast==ct,c("gene","logFC")],dd[,c("gene","log2FoldChange")],by="gene")
   stopifnot(nrow(b)==r$n[i],abs(cor(b$logFC,b$log2FoldChange,method="spearman")-r$rho[i])<1e-7)
   data.frame(tissue=tis,diet=ct,b,percentile_new=100*rank(b$logFC)/nrow(b),percentile_GEO=100*rank(b$log2FoldChange)/nrow(b))
 })
 out(do.call(rbind,pairs),"1d_ranks")
 # Same 25 by 25 bins, including zero-count bins, for each comparison.
 bins=lapply(seq_along(pairs),function(i){
  d=pairs[[i]];fr=table(cut(d$percentile_new,0:25*4),cut(d$percentile_GEO,0:25*4))
  stopifnot(sum(fr)==r$n[i])
  data.frame(tissue=d$tissue[1],diet=d$diet[1],expand.grid(x0=0:24*4,y0=0:24*4),count=as.vector(fr),rho=r$rho[i])
 })
 out(do.call(rbind,bins),"1d_density")
 out(subset(a,contrast=="WD",select=c(gene,tissue,logFC,P.Value,adj.P.Val)),"2ab_volcano")
 keys=c("Nr1h4","Fgf15","Slc10a2","Cyp7a1","Ehhadh","Pex11a","Acaa1a","Ppara")
 out(subset(a,contrast!="DxP"&((tissue=="ileum"&gene%in%keys[1:3])|(tissue=="liver"&gene%in%keys[4:8]))),"2c_intervals")
 hm=tb("logCPM_liver");rn=tb("18_joint_markers");sl=qc[qc$Tissue=="liver",]
 sl=sl[order(match(sl$group,c("CHD_Control","CHD_Treatment","HFD_Control","HFD_Treatment")),sl$Rep),]
 e=as.matrix(hm[match(rn$gene,hm$gene),sl$SRR]);colnames(e)=sl$short
 z=t(scale(t(e)))
 out(data.frame(gene=rn$gene,e),"3ac_logCPM");out(data.frame(gene=rn$gene,z),"3a_Z")
 out(rn,"3b_effects")
 out(subset(tb("19_PPAR_samples"),genotype%in%c("LWT","LKO"),select=c(sample,genotype,drug,Ehhadh,Pex11a)),"4ab_samples")
 out(subset(tb("11_liver_specific"),gene%in%rn$gene),"4abc_interaction")
 out(subset(tb("05_microarray"),gene%in%c("Cyp7a1","Nr0b2")),"4de_hormone")
 out(tb("14_reference_checks"),"4f_checks")
 sets=tb("13_all_signatures")
 rankframe=do.call(rbind,lapply(c("CHD","WD"),function(cc){
  d=a[a$tissue=="liver"&a$contrast==cc,];d$rank_pct=rank(d$t)/nrow(d)*100
  v=merge(sets,d[,c("gene","contrast","logFC","t","rank_pct")],by="gene")
  v[order(v$set,v$rank_pct),]
 }))
 out(rankframe,"5ab_ranks")
 out(subset(tb("15_set_tests"),rule%in%c("main","rho05","estimate")),"5c_camera")
 sc=tb("16_scores"); st=tb("17_scores_check")
 out(sc[,c("GSM","SRR","short","group","P_up","F_up")],"6ab_scores")
 out(subset(st,set%in%c("P_up","F_up")),"6ad_differences")
 # Signed mean differences under all 20 possible labels, 3 samples versus 3.
 byDiet=function(diet)sc[match(paste0(if(diet=="WD")"W" else "C",rep(c("V","P"),each=3),1:3),sc$short),]
 wd=byDiet("WD");yy=wd$P_up;delta=mean(yy[4:6])-mean(yy[1:3])
 group=combn(6,3)
 df=data.frame(trio=apply(group,2,function(ix)paste(wd$short[ix],collapse=" ")),
     diff=apply(group,2,function(ix)mean(yy[ix])-mean(yy[-ix])))
 df$tail=abs(df$diff)>=abs(delta)-1e-10
 df$observed=abs(df$diff-delta)<1e-10
 stopifnot(sum(df$tail)==2,nrow(df)==20)
 out(df[order(df$diff),],"6c_permutation")
 zz=do.call(rbind,lapply(c("CHD","WD"),function(diet){
  dat=byDiet(diet)
  do.call(rbind,lapply(c("P_up","F_up"),function(sn){
    y=dat[[sn]];loo=sapply(1:6,function(i)mean(y[setdiff(4:6,i)])-mean(y[setdiff(1:3,i)]))
    data.frame(diet,set=sn,omit=dat$short,delta=loo,full=mean(y[4:6])-mean(y[1:3]))
  }))
 }))
 out(zz,"6d_omit")
 a1=subset(a,tissue=="liver"&gene=="Ehhadh"&contrast=="WD")
 z=subset(tb("21_leave1_genes"),gene=="Ehhadh")
 nr=match(z$run,sc$GSM);z$run=ifelse(is.na(nr),z$run,sc$short[nr])
 out(rbind(data.frame(run="Full",a1),z),"6e_refit")
}
build_panels()
