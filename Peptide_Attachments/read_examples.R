# Run in the extracted Atlas directory. Only reads and prints stored rows.
# No fitting, transformation, testing, or writes. All variables stay local.
local({
  get_rows <- function(name, folder="source_data") {
    read.csv(file.path(folder,paste0(name,".csv")),check.names=FALSE)
  }
  show_rows <- function(x) print(x, row.names=FALSE,digits=6)
  cat("\n图 1  文库与排序核对。logFC 为环肽减载体，log2FoldChange 为未翻转的原表值，原表方向编码未核实。\n")
  s <- get_rows("1abc_samples")
  show_rows(subset(s,Tissue=="liver" & short=="CV1"))
  show_rows(get_rows("08_orientation","tables"))
  z <- get_rows("1d_ranks")
  show_rows(subset(z,tissue=="liver" & diet=="WD" & gene=="Cyp7a1"))
  cat("\n图 2  高脂日粮，按样本标签计算的环肽减载体。\n")
  u <- get_rows("2c_intervals")
  show_rows(subset(u,contrast=="WD" & ((tissue=="liver" & gene %in% c("Ehhadh","Cyp7a1")) |
                   (tissue=="ileum" & gene=="Fgf15")),select=c(gene,tissue,logFC,CI.L,CI.R,P.Value,adj.P.Val)))
  cat("\n图 3  Ehhadh 的 logCPM、行标准化值与各研究效应依次列出。\n")
  for(nm in c("3ac_logCPM","3a_Z","3b_effects")) {
    cat(nm,"\n"); show_rows(subset(get_rows(nm),gene=="Ehhadh"))
  }
  cat("\n图 4  非诺贝特与基因型交互，激素阵列的探索性对比及基因集检查。\n")
  cat("GSE29426 每组 2 个阵列，独立性未确认。最后一表的 n 为基因数。\n")
  show_rows(subset(get_rows("4abc_interaction"),gene %in% c("Ehhadh","Pex11a")))
  show_rows(get_rows("4de_hormone"))
  show_rows(subset(get_rows("4f_checks"),source=="FGF"))
  cat("\n图 5  高脂日粮，P 和 F 诱导集在三种相关性设定下的 CAMERA 结果。\n")
  show_rows(subset(get_rows("5c_camera"),contrast=="WD" & set %in% c("P_up","F_up")))
  cat("\n图 6  评分差，精确置换双侧尾部及 Ehhadh 已保存的敏感性检查。\n")
  show_rows(get_rows("6ad_differences"))
  show_rows(subset(get_rows("6c_permutation"),tail==TRUE))
  show_rows(get_rows("6e_refit")[,c("run","logFC","CI.L","CI.R")])
})
