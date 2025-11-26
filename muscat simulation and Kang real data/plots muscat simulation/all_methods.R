library(RColorBrewer)

# 颜色配置
all_colours = c(
  brewer.pal(6, "Reds")[6:2],                               # distinct 5种
  brewer.pal(5, "Blues")[5:2],                              # edgeR 4种
  brewer.pal(7, "Greens")[7:2],                             # limma 6种
  brewer.pal(4, "Greys")[4:2],                              # MM 3种
  brewer.pal(5, "RdPu")[5:2],                               # scDD-KS 4种
  brewer.pal(5, "BuPu")[5:2],                               # scDD-perm 4种
  colorRampPalette(brewer.pal(9, "Oranges"))(5),            # ORM 5种
  brewer.pal(3, "Purples")[3:2]                             # Seurat 2种
)

# 方法列表
all_methods = c(
  ",distinct.basics",
  ",distinct.cpm",
  ",distinct.linnorm",
  ",distinct.logcounts",
  ",distinct.vstresiduals",
  ",edgeR.mean.basics",
  ",edgeR.mean.linnorm",
  ",edgeR.sum.counts",
  ",edgeR.sum.scalecpm",
  ",limma-trend.mean.basics",
  ",limma-trend.mean.linnorm",
  ",limma-trend.mean.logcounts",
  ",limma-trend.mean.vstresiduals",
  ",limma-trend.sum.scalecpm",
  ",limma-voom.sum.counts",
  ",MM-dream2",
  ",MM-nbinom",
  ",MM-vst",
  ",scDD.basics",
  ",scDD.cpm",
  ",scDD.linnorm",
  ",scDD.vstresiduals",
  ",permscdd.basics",
  ",permscdd.cpm",
  ",permscdd.linnorm",
  ",permscdd.vstresiduals",
  ",orm.basics",
  ",orm.cpm",
  ",orm.linnorm",
  ",orm.logcounts",
  ",orm.vstresiduals",
  ",seurat.cpm",        # Seurat只有cpm
  ",seurat.logcounts"   # Seurat只有logcounts
)

# 方法名称
methods_names = c(
  "distinct.basics",
  "distinct.cpm",
  "distinct.linnorm",
  "distinct.logcounts",
  "distinct.vstresiduals",
  "edgeR.basics",
  "edgeR.linnorm",
  "edgeR.counts",
  "edgeR.cpm",
  "limma-trend.basics",
  "limma-trend.linnorm",
  "limma-trend.logcounts",
  "limma-trend.vstresiduals",
  "limma-trend.cpm",
  "limma-voom.counts",
  "MM-dream2",
  "MM-nbinom",
  "MM-vstresiduals",
  "scDD-KS.basics",
  "scDD-KS.cpm",
  "scDD-KS.linnorm",
  "scDD-KS.vstresiduals",
  "scDD-perm.basics",
  "scDD-perm.cpm",
  "scDD-perm.linnorm",
  "scDD-perm.vstresiduals",
  "ORM.basics",
  "ORM.cpm",
  "ORM.linnorm",
  "ORM.logcounts",
  "ORM.vstresiduals",
  "Seurat.cpm",
  "Seurat.logcounts"
)

# 排序
ordering = order(methods_names)
all_methods = all_methods[ordering]
methods_names = methods_names[ordering]
all_colours = all_colours[ordering]

# 绘图用的完整方法列表（包含permscdd）
all_methods_plot = all_methods
methods_names_plot = methods_names
all_colours_plot = all_colours
