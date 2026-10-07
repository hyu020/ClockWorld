**ClockWorld 0.6.0 用户指南**

ClockWorld 提供 GC160 和 GC12 两个 GlobalClock 甲基化年龄模型，并计算甲基化年龄与实际年龄的差值、年龄回归残差，以及可选的细胞组成调整残差。所有年龄和加速度结果均以年为单位。

**安装和加载**

```r
install.packages("remotes")
remotes::install_github("hyu020/ClockWorld")
library(ClockWorld)
```

如需固定使用本版本，在安装时增加 `ref = "v0.6.0"`。若仓库访问需要身份验证，请通过 GITHUB_PAT 提供自己的 GitHub 访问令牌。年龄预测只依赖 R 自带的 stats、utils。

版本发布的源码 tar.gz 已附带编译后的英文教程，安装后可用 `vignette("GlobalClock", package = "ClockWorld")` 打开。从 GitHub 源代码安装时若也要构建教程，请先安装 knitr、rmarkdown 并准备 Pandoc，再在安装命令中增加 `build_vignettes = TRUE`。中文指南的 HTML 版本始终随包提供，可用 `system.file("guide", "User_Guide_zh.html", package = "ClockWorld")` 找到。

**模型和输入**

GC160 使用 160 个 CpG，GC12 使用 12 个 CpG。两者共用 5 个位点，因此同时计算只需 167 个不同 CpG。GC12 有独立的系数和截距，输入 beta 后直接计算，不需要再次标准化。

```r
clockworld_models()
```

输入必须是数值型 CpG × 样本矩阵：行名为 CpG 编号，列名为唯一的样本编号，beta 在 0–1 范围内，缺失值写作 NA。包不会猜测矩阵方向。带样本名的年龄向量会按编号匹配；未命名向量必须与矩阵列顺序一致。重复样本名、重复 CpG、无法匹配的年龄或超出范围的 beta 会提示错误。

**加载小型示例**

```r
data(globalclock_example)
d <- globalclock_example
dim(d$beta)
head(d$metadata)
age <- setNames(d$metadata$chronAge, d$metadata$sample_id)
```

该对象包含 167 × 42 的 beta 矩阵、样本信息和两个模型的预期结果。数据来自 [GSE141682](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE141682) 的42名健康汉族个体，年龄18–62岁，男女各21名，检测平台为 EPIC v1。本示例使用公开 IDAT 经 minfi preprocessNoob 单样本染料校正获得的 beta，与 GEO 样本表发布的 ChAMP/BMIQ beta 处理方式不同。

所有42份样本均通过既有样本质量筛选，具有年龄和167个位点的有效 beta；没有按预测误差筛选样本，也没有添加人为缺失值。它用于演示使用方法，不能单独作为新的临床验证证据。

`d$expected` 保存年龄、DeltaAge 和全队列 ResidualEAA 的预期数值，便于核对。CSV 版本可从安装目录读取：

```r
beta_file <- system.file("extdata", "example_beta.csv", package = "ClockWorld")
meta_file <- system.file("extdata", "example_metadata.csv", package = "ClockWorld")
beta_csv <- read.csv(beta_file, row.names = 1, check.names = FALSE)
metadata_csv <- read.csv(meta_file)
```

**计算甲基化年龄和加速度**

```r
result <- score_globalclock(d$beta, chronAge = age)
head(result[, c("sample_id", "model", "DNAmAge",
                "chronAge", "DeltaAge", "ResidualEAA")])
gc160 <- score_globalclock(d$beta, model = "GC160", chronAge = age)
gc12 <- score_globalclock(d$beta, model = "GC12", chronAge = age)
```

DNAmAge 是模型截距加上各位点 beta 与系数乘积之和。实际年龄不参与年龄预测；只有计算加速度时才需要提供实际年龄。

DeltaAge = DNAmAge − 实际年龄，表示直接年龄差值。单个样本也能计算。

ResidualEAA 是 DNAmAge 对实际年龄进行带截距线性回归后的残差，表示相对于指定年龄参照的偏离。两个模型分别拟合。正值表示该样本的甲基化年龄相对于参照偏高，负值表示偏低。队列自身拟合得到的残差平均接近零是回归性质，不能解释为全队列都没有年龄加速。这里的“加速度”以年为单位，不是每年增加多少岁的纵向变化速率。

输出每行对应一个样本和一个模型。主要列为 DNAmAge、chronAge、DeltaAge、ResidualEAA，以及位点覆盖、绝对系数权重覆盖、缺失数量、补值数量和计算状态。IEAA 未请求时为 NA，状态为 not_requested。

**指定共同参考并用于新样本**

病例与对照比较时，可用同一组对照样本建立参照；连续批次也可复用同一回归式。下面用示例中覆盖不同年龄的一半样本演示：

```r
reference_ids <- d$metadata$sample_id[seq(1, nrow(d$metadata), by = 2)]
reference_result <- score_globalclock(
  d$beta, chronAge = age, reference_samples = reference_ids)
reference <- attr(reference_result, "eaa_reference")

one_sample <- score_globalclock(
  d$beta[, 42, drop = FALSE], chronAge = age[42], reference = reference)
one_sample[, c("model", "DNAmAge", "ResidualEAA")]
```

参考对象记录每个模型的系数、参考样本编号、样本数和残差自由度。下例将其存入临时目录，再重新读入应用；正式研究可改为自己的保存位置：

```r
reference_file <- file.path(tempdir(), "GlobalClock_reference.rds")
saveRDS(reference, reference_file)
saved_reference <- readRDS(reference_file)
reused_result <- score_globalclock(
  d$beta, chronAge = age, reference = saved_reference)
```

已有回归式可以用于一个新样本。新拟合的 ResidualEAA 至少需要三个年龄完整、预测有效且年龄有变异的参考样本。实际研究应让参考样本充分覆盖待分析的年龄范围。

若不同组织或队列确实需要不同参照，可提供按样本编号命名的 group 向量。同一参照可以比较病例与对照；把病例与对照各自拟合并中心化，会掩盖组间平均差异。不同队列独立拟合的残差也具有不同参照，跨队列比较前应统一计算方法。

**缺失位点与补值**

```r
coverage <- clockworld_probe_coverage(d$beta)
head(coverage)
```

默认 strict 要求本模型的必要位点全部有效。一个模型不能计算时，另一个仍按自身位点计算。训练中位数补值需要明确指定：

```r
imputed_result <- score_globalclock(
  d$beta, chronAge = age, missing_policy = "training_median")
```

补值要求有效位点比例至少80%，观测到的绝对系数权重比例至少90%。补值采用随模型保存的训练中位数，不从待测样本估计。GC12 缺失一个高权重位点时，即使位点数覆盖较高，也可能达不到权重覆盖要求。

下面仅为演示，在内存副本中设置一个 GC12 低权重位点缺失；原示例保持完整：

```r
w <- read.csv(system.file("extdata", "GC12_coefficients.csv", package = "ClockWorld"))
demo_beta <- d$beta
probe <- w$cpg[which.min(abs(w$coefficient))]
demo_beta[probe, 1] <- NA
strict_result <- score_globalclock(demo_beta, "GC12", chronAge = age)
median_result <- score_globalclock(
  demo_beta, "GC12", chronAge = age, missing_policy = "training_median")
head(median_result[, c("sample_id", "DNAmAge", "status", "imputed_cpg_n")])
```

status 为 complete 表示完整位点评分，training_median_imputed 表示补值后评分，missing_required_cpg 或 insufficient_coverage 表示对应方法不能计算。strict 与补值结果必须保留方法标识，并分别建立年龄加速度参照；包会拒绝把一种方法的已声明参照用于另一种方法。

**已有预测结果的加速度和可选 IEAA**

```r
gc160_age <- setNames(gc160$DNAmAge, gc160$sample_id)
acceleration <- compute_eaa(gc160_age, age, clock_id = "GC160")
head(acceleration)
```

如果已有独立获得的细胞比例，可请求 IEAA。cellCounts 应为样本 × 细胞类型的数值矩阵，行名与样本编号一致，比例在0–1范围内。IEAA 使用实际年龄和细胞比例调整后的残差；比例总和为1时省去一个参考细胞类型，并去除常量或冗余列。拟合需要超过两个残差自由度。

示例不提供细胞比例，因此下面是自有数据的调用形式，需先准备 cellCounts：

```r
# 使用自己的细胞比例矩阵
# ieaa <- compute_eaa(gc160_age, age, cellCounts = cellCounts,
#                     method = c("DeltaAge", "ResidualEAA", "IEAA"),
#                     clock_id = "GC160")
```

包不估计细胞比例。没有细胞比例时，IEAA 返回 NA 并说明原因，年龄差值和常规残差仍可计算。GC160、GC12 目前没有规定的 EEAA 复合指标，本版不提供 EEAA。

**导出、常见问题与旧版本迁移**

```r
output_file <- file.path(tempdir(), "GlobalClock_results.csv")
write.csv(result, output_file, row.names = FALSE)
output_file
```

正式保存时将 output_file 改为自己的路径。

- 没有实际年龄：可以计算 DNAmAge，加速度为 NA。
- 年龄缺失：只影响该样本的加速度。
- 样本少或年龄相同：仍提供年龄和有效 DeltaAge，不能新拟合常规残差。
- 全 NA 或覆盖不足：仅相应样本及模型的预测为 NA。
- 负值或极端预测：不自动截断，应结合样本和模型的适用范围解释。
- 只有 Ct 或 PCR 结果：本包输入为 beta，不包含 Ct 转换或未经验证的实验校准。

0.6.0 只包含 GC160 和 GC12。`score_clockworld()` 与 `score_globalclock()` 调用同一实现。旧版 parent/lite、k、generation 等选择方式不能直接换算到新模型；复现旧结果请安装对应历史标签，不要只替换名称后将数值视为同一模型。

软件引用可通过 `citation("ClockWorld")` 查看。原始数据请同时注明 GSE141682 和所用 noob 预处理。本包提供冻结模型的数组 beta 计算，不宣称 qPCR/qMSP 实验验证或临床诊断能力。
