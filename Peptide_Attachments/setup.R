# Use a project-local library. No change to the R installation or user profile.
options(timeout=max(600,getOption("timeout")))
dir.create("lib",showWarnings=FALSE)
.libPaths(c(normalizePath("lib"),.libPaths()))
need=c("statmod","locfit","limma","edgeR")
ver=c("1.5.3","1.5-9.12","3.68.5","4.10.7")
archives=file.path("packages",paste0(need,"_",ver,".zip"))
if(.Platform$OS.type=="windows" && getRversion()>="4.6" && getRversion()<"4.7" && all(file.exists(archives))){
 for(i in seq_along(need)){
  dest=file.path("lib",need[i],"DESCRIPTION")
  if(!file.exists(dest))unzip(archives[i],exdir="lib")
 }
}
if(!all(vapply(need,requireNamespace,logical(1),quietly=TRUE))){
 options(repos=c(CRAN="https://cloud.r-project.org"))
 if(!requireNamespace("BiocManager",quietly=TRUE))install.packages("BiocManager",lib=.libPaths()[1])
 BiocManager::install(need,lib=.libPaths()[1],ask=FALSE,update=FALSE)
}
stopifnot(all(vapply(need,requireNamespace,logical(1),quietly=TRUE)))
