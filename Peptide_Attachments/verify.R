# Integrity of frozen downloaded tables, annotations and original Windows R archives.
local({
 x=read.csv("checksums.csv",stringsAsFactors=FALSE)
 x=x[!startsWith(x$file,"packages/") | file.exists(x$file),]
 missing=x$file[!file.exists(x$file)]
 if(length(missing))stop("Missing file(s): ",paste(missing,collapse=", "))
 diff=x$file[as.character(tools::md5sum(x$file))!=x$md5]
 if(length(diff))stop("Checksum mismatch: ",paste(diff,collapse=", "))
 cat("Verified",nrow(x),"local input files.\n")
})

# Confirm grouping independently against GEO sample characteristics (not filenames).
local({
 con=gzfile("data/design.gz","rt")
 rawgeo=readLines(con,warn=FALSE,encoding="UTF-8")
 close(con)
 field=function(key){
  h=rawgeo[startsWith(rawgeo,paste0(key,"\t"))]
  stopifnot(length(h)==1L)
  gsub('"','',strsplit(h,"\t",fixed=TRUE)[[1]][-1])
 }
 ch=rawgeo[startsWith(rawgeo,"!Sample_characteristics_ch1\t")]
 pick=function(key) {
  h=ch[grepl(paste0('"',key,': '),ch,fixed=TRUE)]
  stopifnot(length(h)==1L)
  sub(paste0('^',key,': '),'',gsub('"','',strsplit(h,"\t",fixed=TRUE)[[1]][-1]))
 }
 ti=do.call(rbind,strsplit(field("!Sample_title"),"_",fixed=TRUE))
 stopifnot(nrow(ti)==24L,all(pick("genotype")=="LDLr -/-"),all(ti[,1]==pick("diet")),
           all(ti[,2]==tolower(pick("tissue"))),
           all(sub("[0-9]+$","",ti[,3])==ifelse(pick("treatment")=="peptide","Treatment","Control")),
           setequal(pick("treatment"),c("control","peptide")))
 cat("Verified all 24 GEO diet, tissue, genotype and treatment fields.\n")
})

