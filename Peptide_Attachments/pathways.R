# Additional, exploratory annotation-based contrasts. The source files are the
# exact Reactome and UniProt responses. Restrict mappings to Mus musculus (10090).
local({
 folder="reactome"
 ids=c("390247","390918","77289","194068","191273")
 pathways=paste0("R-MMU-",ids)
 labels=c("Beta-oxidation of very long chain fatty acids","Peroxisomal lipid metabolism",
          "Mitochondrial Fatty Acid Beta-Oxidation","Bile acid and bile salt metabolism","Cholesterol biosynthesis")
 stopifnot(readLines(file.path(folder,"version.json"),warn=FALSE)[1]=="99")
 # Match only top-level UniProt entries in this frozen JSON layout.
 # Assert against the schema-class counts to reject any missing or duplicate rows.
 extractU=function(id) {
  raw=paste(readLines(file.path(folder,paste0(id,".json")),warn=FALSE,encoding="UTF-8"),collapse="")
  hits=regmatches(raw,gregexpr('"databaseName":"UniProt","identifier":"[A-Z0-9-]+"',raw,perl=TRUE))[[1]]
  a=sub('"$','',sub('^.*"identifier":"','',hits))
  b=regmatches(raw,gregexpr('"schemaClass":"Reference(GeneProduct|Isoform)"',raw,perl=TRUE))[[1]]
  stopifnot(length(a)==length(b),!anyDuplicated(a))
  a
 }
 ppids=lapply(ids,extractU)
 stopifnot(all(lengths(ppids)==c(11,26,37,49,27)))
 map=do.call(rbind,lapply(list.files(folder,pattern="^mapping[0-9]+\\.tsv$",full.names=TRUE),function(f)read.delim(f,header=TRUE,quote="",col.names=c("accession","symbol","taxid"),colClasses="character")))
 stopifnot(!anyDuplicated(map$accession),all(map$taxid=="10090"),setequal(map$accession,unique(unlist(ppids))))
 paths=setNames(lapply(ppids,function(v)unique(map$symbol[match(v,map$accession)])),pathways)
 stopifnot(all(nzchar(unlist(paths))),!anyNA(unlist(paths)))
 info=do.call(rbind,lapply(seq_along(ids),function(j){
   acc=ppids[[j]];gene=map$symbol[match(acc,map$accession)]
   idx=match(gene,rownames(o$expr))
   data.frame(pathway=pathways[j],name=labels[j],accession=acc,gene=gene,in_liver=!is.na(idx),
    CHD=o$tab$CHD$logFC[idx],WD=o$tab$WD$logFC[idx],WDq=o$tab$WD$adj.P.Val[idx],DxP=o$tab$DxP$logFC[idx],
    P_up=gene%in%S$P_up)
 }))
 saveT(info,"27_Reactome_members")
 out=do.call(rbind,lapply(c("estimated","fixed","remove_P_up"),function(setting){
  testing=if(setting=="remove_P_up") lapply(paths,setdiff,S$P_up) else paths
  ca=cam(o$voom,o$X,o$K,testing,"GSE104914",if(setting!="fixed")NA_real_ else .01)
  ca$q=p.adjust(ca$p,"BH")
  ca$total=lengths(testing)[ca$set]
  ca$positive=mapply(function(k,ct)sum(o$tab[[ct]]$logFC[o$tab[[ct]]$gene%in%testing[[k]]]>0),ca$set,ca$contrast)
  data.frame(setting,ca)
 }))
 stopifnot(nrow(out)==45,all(out$n>0))
 saveT(out,"28_Reactome_camera")
 print(out,digits=4)
})
