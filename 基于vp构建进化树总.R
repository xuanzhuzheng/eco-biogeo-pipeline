# ============================================================
# V.PhyloMaker2 v0.1.0 + LCVP 骨架 + S3（种级挂靠）
# ============================================================

library(V.PhyloMaker2)
library(ape)

# ---- 1. 读数据 ----
sp <- read.csv("E:/your/file_path/latinspecies_corrected.csv",
               stringsAsFactors = FALSE, fileEncoding = "UTF-8")

# ---- 2. 去重（Pieris_japonica / Rubus_fockeanus 各重复一次）----
if (any(duplicated(sp$species))) {
  cat("去重前：", nrow(sp), "行\n")
  sp <- sp[!duplicated(sp$species), ]
  rownames(sp) <- NULL
  cat("去重后：", nrow(sp), "行\n")
}

# 属名再对齐一次（防 CSV 手动改的时候出错）
sp$genus <- sapply(strsplit(sp$species, "_"), `[`, 1)

# ---- 3. 加载 LCVP 骨架 + 对应 nodes（S3 → 用 .2 那套）----
data("GBOTB.extended.LCVP", package = "V.PhyloMaker2")
data("nodes.info.2.LCVP",   package = "V.PhyloMaker2")  # S3 种级挂靠，配 .2
data("tips.info.LCVP",      package = "V.PhyloMaker2")  # 可选，phylo.maker 内部会用到

cat("树 tip 数：", length(GBOTB.extended.LCVP$tip.label), "\n")
cat("nodes.info.2.LCVP 行数：", nrow(nodes.info.2.LCVP), "\n")

# ---- 4. 挂靠建树（S3）----
set.seed(123)
result <- phylo.maker(
  sp.list   = sp[, c("species", "genus", "family")],
  tree      = GBOTB.extended.LCVP,
  nodes     = nodes.info.2.LCVP,     # ← 配 .2，S3 用种级挂靠位
  scenarios = "S3"
)

tree <- result$scenario.3

# ---- 5. 拆二叉（下游 picante/NRI-NTI 要求二叉）----
tree.binary <- multi2di(tree, random = TRUE)

# ---- 6. 挂靠成功率核查 ----
cat("\n物种名录数：", nrow(sp), "\n")
cat("树中 tip 数：", length(tree.binary$tip.label), "\n")
missed <- setdiff(sp$species, tree.binary$tip.label)
if (length(missed) > 0) {
  cat("⚠ 未挂靠成功的物种（", length(missed), "个）：\n", sep = "")
  writeLines(missed)
} else {
  cat("✅ 全部 560 物种挂靠成功\n")
}

# ---- 7. 保存 ----
outdir <- "E:/your/file_path"
if (!dir.exists(outdir)) dir.create(outdir, recursive = TRUE)

write.tree(tree.binary, paste0(outdir, "/phylo_tree_LCVP_S3.nwk"))
saveRDS(result,        paste0(outdir, "/vphylomaker_result_LCVP_S3.rds"))

# 简单可视化（高分辨率 PNG）
png(paste0(outdir, "/phylo_tree_LCVP_S3.png"),
    width = 1200, height = 8000, res = 150)
plot(tree.binary, cex = 0.25, label.offset = 0.02, no.margin = TRUE)
title("Phylogeny (V.PhyloMaker2, LCVP, S3)")
dev.off()

# Newick 也顺便存一份（FigTree/iTOL 通用）
cat("✅ 树文件已保存至：", outdir, "\n")
