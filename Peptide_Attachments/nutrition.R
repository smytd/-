# Exploratory nutrition comparisons using the same filtered universe and voom weights.
# Both use the measured CHD vehicle arm as their common reference. They are correlated.
Knut=makeContrasts(diet=WV-CV,combined=WP-CV,levels=o$X)
Nfit=eBayes(contrasts.fit(lmFit(o$voom,o$X),Knut),robust=TRUE)
nutr=lapply(colnames(Knut),function(k){
 tb=topTable(Nfit,coef=k,n=Inf,sort.by="none",confint=TRUE,adjust.method="BH")
 data.frame(gene=rownames(tb),contrast=k,tb,row.names=NULL)
})
saveT(do.call(rbind,nutr),"23_diet_liver")
u=function(t) unname(t$logFC[match(markL,t$gene)])
uq=function(t) unname(t$adj.P.Val[match(markL,t$gene)])
means=sapply(glist,function(x)rowMeans(o$expr[markL,idL$group==x,drop=FALSE]))
margins=data.frame(gene=markL,means,diet=u(nutr[[1]]),qDiet=uq(nutr[[1]]),CHD=u(o$tab$CHD),qCHD=uq(o$tab$CHD),WD=u(o$tab$WD),qWD=uq(o$tab$WD),interaction=u(o$tab$DxP),qInteraction=uq(o$tab$DxP),combined=u(nutr[[2]]),qCombined=uq(nutr[[2]]))
stopifnot(max(abs(with(margins,diet+WD-combined)))<1e-6)
print(margins[,c(1,6:15)],digits=3)
saveT(margins,"24_diet_nodes")
saveT(data.frame(gene=rownames(raw),raw,check.names=FALSE),"25_estimated_counts")
# Source membership and the 12 measured libraries behind Fig 5 and Fig 6.
zset=do.call(rbind,lapply(names(S),function(k){
 u=match(S[[k]],rownames(o$expr))
 data.frame(set=k,gene=S[[k]],mapped=!is.na(u),CHD=o$tab$CHD$logFC[u],WD=o$tab$WD$logFC[u],interaction=o$tab$DxP$logFC[u],qWD=o$tab$WD$adj.P.Val[u])
}))
saveT(zset,"26_members")
# Summary for the normalization / sensitivity checks, no random draws.

