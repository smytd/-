# Metadata audit only. No expression processing, model fitting or plotting.
local({
 dir.create("audit",showWarnings=FALSE)
 put=function(x,n)write.csv(x,file.path("audit",paste0(n,".csv")),row.names=FALSE,na="")
 header=function(f){
  h=gzfile(file.path("data",paste0(f,".gz")),"rt")
  on.exit(close(h))
  ans=character()
  repeat{
   z=readLines(h,n=1,warn=FALSE)
   if(!length(z))stop("Matrix header not found")
   if(startsWith(z,'"ID_REF"')||startsWith(z,"ID_REF")){ans=c(ans,z);break}
   ans=c(ans,z)
  }
  pull=function(prefix){
   l=ans[startsWith(ans,prefix)]
   stopifnot(length(l)==1)
   gsub('"','',strsplit(l,"\t",fixed=TRUE)[[1]][-1],fixed=TRUE)
  }
  id=pull("!Sample_geo_accession")
  stopifnot(identical(id,pull('"ID_REF"')),!anyDuplicated(id))
  y=data.frame(column=seq_along(id),GSM=id,title=pull("!Sample_title"),platform=pull("!Sample_platform_id"))
  if(f=="GSE73298"){
    for(s in c("genotype","treatment")){
     vals=pull(paste0('!Sample_characteristics_ch1\t"',s,': '))
     y[[s]]=sub(paste0(s,": "),"",vals,fixed=TRUE)
    }
  }
  y
 }
 a=header("GSE73298")
 d=read.csv("tables/10_PPAR_design.csv");e=read.csv("tables/19_PPAR_samples.csv")
 ab=read.csv("source_data/4ab_samples.csv")
 stopifnot(nrow(a)==34,identical(a$GSM,d$id),identical(a$title,d$title),identical(a$genotype,d$genotype),
  identical(a$treatment,d$drug),identical(a$GSM,e$sample),identical(a$genotype,e$genotype),identical(a$treatment,e$drug))
 a$block=ifelse(a$genotype%in%c("LWT","LKO"),"hepatocyte","whole_body")
 nms=c("LWT","LKO","WT","KO")
 a$group=paste(a$genotype,ifelse(a$treatment=="vehicle","V","F"),sep="_")
 gps=paste(rep(nms,each=2),c("V","F"),sep="_")
 a$n=as.integer(table(a$group)[a$group])
 a$in_Fig4ab=a$GSM%in%ab$sample
 stopifnot(identical(a$GSM[a$block=="hepatocyte"],ab$sample),
  identical(a$genotype[a$in_Fig4ab],ab$genotype),identical(a$treatment[a$in_Fig4ab],ab$drug))
 put(a,"GSE73298_samples")
 grp=do.call(rbind,lapply(gps,function(k){
  m=a[a$group==k,];data.frame(group=k,model=m$block[1],genotype=m$genotype[1],arm=m$treatment[1],n=nrow(m),GSM=paste(m$GSM,collapse=" "))
 }))
 stopifnot(all(grp$n==c(4,5,4,5,4,4,3,5)))
 put(grp,"GSE73298_groups");print(grp[,1:5])
 contrasts=do.call(rbind,lapply(0:1,function(b){
  k=b*4
  do.call(rbind,lapply(c("wt","ko","dep"),function(which){
    idx=switch(which,wt=c(2,1),ko=c(4,3),dep=c(2,1,4,3))+k
    w=grp[idx,];used=a[a$group%in%w$group,]
    data.frame(block=grp$model[k+1],term=which,order_of_groups=paste(w$group,collapse=" / "),
      coefficients=if(which=="dep")"+1 -1 -1 +1" else "+1 -1",
      n_per_group=paste(w$n,collapse=" / "),n_in_contrast=nrow(used),n_in_four_group_fit=sum(grp$n[k+1:4]),
      output=if(b==0)"11_liver_specific" else "12_whole_body",
      use=if(b==0)switch(which,wt="Signature selection and Fig3b,4c",ko="Fig3b,4c",dep="Signature selection and Fig4a-c") else
       if(which=="ko")"coefficient only" else "held-out CAMERA, table14",
      GSM_by_group=paste(w$GSM,collapse=" / "))
  }))
 }))
 put(contrasts,"GSE73298_contrasts");print(contrasts[,c(1:3,5:7)])
 b=header("GSE29426")
 h=read.csv("tables/05_microarray.csv",nrows=1,check.names=FALSE)
 k=read.csv("source_data/4de_hormone.csv",nrows=1,check.names=FALSE)
 stopifnot(nrow(b)==6,identical(b$GSM,names(h)[2:7]),identical(b$GSM,names(k)[2:7]))
 b$arm=sub("^WT, ([^,]+), .*$","\\1",b$title)
 stopifnot(identical(b$arm,rep(c("Vehicle","FGF15","FGF19"),each=2)))
 b$arrays_per_arm=as.integer(table(b$arm)[b$arm])
 b$individual_mouse_count=NA_integer_;b$pooling="unconfirmed";b$biological_independence="unconfirmed"
 put(b,"GSE29426_arrays")
 put(do.call(rbind,lapply(c("FGF15","FGF19"),function(k){
  data.frame(contrast=paste(k,"minus Vehicle"),treated_arrays=2,vehicle_arrays=2,arrays_in_contrast=4,arrays_in_three_arm_fit=6,
   treated_GSM=paste(b$GSM[b$arm==k],collapse=" "),shared_vehicle_GSM=paste(b$GSM[b$arm=="Vehicle"],collapse=" "),
   biological_independence="unconfirmed",interpretation="exploratory array-level comparison")
 })),"GSE29426_contrasts")
 print(b[,c(2,3,5,6)])
})
