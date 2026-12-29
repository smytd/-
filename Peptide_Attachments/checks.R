# 8. Compare equal-weight module scores at sample level. No cross-tissue pairing is assumed.
# resampling here means exhaustively re-labelling 6 measured values, no simulation.
E=o$expr
idL=meta[o$idx,]
signGenes=lapply(S,intersect,rownames(E))
sco=sapply(signGenes,function(g)colMeans(E[g,,drop=FALSE]-rowMeans(E[g,,drop=FALSE])))
saveT(data.frame(idL,sco),"16_scores")
est=function(y,x){
 values=y[x];delta=mean(values[4:6])-mean(values[1:3])
 null=apply(combn(6,3),2,function(z)mean(values[z])-mean(values[-z]))
 loo=sapply(1:6,function(i)mean(values[setdiff(4:6,i)])-mean(values[setdiff(1:3,i)]))
 c(Difference=delta,permP=mean(abs(null)>=abs(delta)-1e-9),minLOO=min(loo),maxLOO=max(loo))
}
st=do.call(rbind,lapply(c("CHD","WD"),function(dit){
 ix=unlist(lapply(if(dit=="WD")glist[3:4] else glist[1:2],function(k)which(idL$group==k)))
 data.frame(diet=dit,set=names(S),t(apply(sco,2,est,x=ix)),row.names=NULL)
}))
st$BH=p.adjust(st$permP,"BH");print(st,digits=3);saveT(st,"17_scores_check")
markL=c("Acox1","Ehhadh","Acaa1a","Acaa1b","Pex11a","Acot1","Ppara","Cpt1a","Hmgcs2","Cyp4a14","Cyp7a1","Cyp8b1","Hmgcr","Nr0b2","Fasn","Scd1")
showT=function(x,k)x[match(k,x$gene),,drop=FALSE]
ld=cbind(data.frame(gene=markL,PPAR_set=markL%in%S$P_up),o$fit$coefficients[markL,],Feno=showT(pp$tab,markL)$wt,liverKO=showT(pp$tab,markL)$ko,dependency=showT(pp$tab,markL)$dep,FGF19=H$logFC[match(markL,H$symbol)],FGF15=af$coefficients[match(markL,rownames(arr)),1],qWD=showT(o$tab$WD,markL)$adj.P.Val)
saveT(ld,"18_joint_markers");print(ld,digits=3)
saveT(data.frame(sample=pm$id,pm[,3:4],t(pa[intersect(markL,rownames(pa)),])),"19_PPAR_samples")
# report the coefficient distributions without treating genes as independent animals.
distr=do.call(rbind,lapply(names(o$tab),function(k){
 d=o$tab[[k]]
 do.call(rbind,lapply(names(S),function(j){
  z=showT(d,signGenes[[j]])
  data.frame(contrast=k,set=j,N=nrow(z),up=sum(z$logFC>0),down=sum(z$logFC<0),med=median(z$logFC),medianRank=median(rank(d$t)[match(z$gene,d$gene)])/nrow(d),q05=sum(z$adj.P.Val<.05))
 }))
}))
saveT(distr,"20_signature_directions");print(distr,digits=3)
# Robustness: recompute the liver model after removing a single library (WD group); re-run without a TMM log-ratio factor by using upper quartile.
sensitivity=function(obj,name){
 ccd=cam(obj$voom,obj$X,obj$K,S,name,.01)
 ccd$q=p.adjust(ccd$p,"BH");ssd=ccd[ccd$contrast=="WD",]
 dat=showT(obj$tab$WD,markL)
 list(g=data.frame(run=name,dat),set=ssd)
}
wdGSM=idL$GSM[idL$Diet=="HFD"]
stress=c(lapply(wdGSM,function(id)sensitivity(fitprep("liver",drop=id),id)),list(sensitivity(fitprep("liver",method="upperquartile"),"upperquartile")))
saveT(do.call(rbind,lapply(stress,'[[','g')),"21_leave1_genes")
saveT(do.call(rbind,lapply(stress,'[[','set')),"22_leave1_signatures")
# Single axis direction check: compare raw RefSeq signs and standardised SRR treatment-minus-control with the same definition.
for(tis in tissues){
 for(ct in c("WD","CHD")){
  dat=Fset[[tis]]$tab[[ct]];cat(tis,ct,"BH<0.05 by direction",sum(dat$adj.P.Val<.05 & dat$logFC<0),sum(dat$adj.P.Val<.05 & dat$logFC>0),"\n")
 }
}


