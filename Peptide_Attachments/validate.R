# Checks are performed on the final result files and do not change any results.
local({
 tbl=function(k)read.csv(list.files("tables",pattern=paste0("^",k,"_.*[.]csv$"),full.names=TRUE))
 d=tbl("01");meta=tbl("03");ref=tbl("10");audit=tbl("08");sigs=tbl("15");scores=tbl("17")
 z=tbl("24");s=tbl("28");members=tbl("27")
 wd=subset(d,contrast=="WD"&tissue=="liver")
 stopifnot(nrow(meta)==24L,nrow(ref)==34L,nrow(audit)==4L,all(audit$rho<0),
  nrow(wd)==14744L,nrow(d)==3L*(16970L+14744L),
  sum(wd$adj.P.Val<.05)==59L,all(is.finite(d$logFC)),
  all(abs(p.adjust(wd$P.Value,"BH")-wd$adj.P.Val)<1e-7),
  abs(wd$logFC[wd$gene=="Ehhadh"]-1.56534545)<.0001,
  all(abs(z$WD-z$CHD-z$interaction)<1e-6),
  all(abs(z$diet+z$WD-z$combined)<1e-6),
  nrow(sigs)==60L,nrow(scores)==8L,
  all(abs(scores$permP[scores$set=="P_up"]-.1)<1e-5),
  sum(sigs$set=="P_up"&sigs$rule=="estimate"&sigs$contrast=="WD"&sigs$n==85L&sigs$q<.05)==1L,
  nrow(s)==45L,length(unique(members$accession))==133L,
  all(tapply(s$p, s$setting, length)==15L),
  all(subset(s,setting=="estimated"&set=="R-MMU-390247"&contrast!="DxP")$positive==11L))
 for(st in unique(s$setting)){
    ss=s[s$setting==st,]
    stopifnot(max(abs(ss$q-p.adjust(ss$p,"BH")))<1e-6)
 }
 files=paste0("figures/Fig",1:6,".png")
 stopifnot(all(file.exists(files)),all(file.size(files)>10000L))
 txt=c("PASS: source identifiers, group counts, gene coverage, main contrast and direction audit.",
       "PASS: within-contrast BH, nutrition contrast identities, scores and signature counts.",
       "PASS: Reactome proteins, pathway multiplicity and direction counts.",
       "PASS: six PNG outputs.")
 writeLines(txt,"tables/validation.txt")
 cat(paste(txt,collapse="\n"),"\n")
 writeLines(capture.output(sessionInfo()),"tables/sessionInfo.txt")
})
