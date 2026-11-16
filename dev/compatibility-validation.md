# ggNetView 修复与兼容性验证

2026-11-16。本轮遵循用户确认的边界：真实错误直接修正，已有使用方法保持不变。修复基于 `b699041`，位于 `codex/compatibility-audit-fixes`，原始 main 工作目录和其既有修改保持原状。

## 调用与图形兼容性

- 对照修改前快照，58 个公开导出的参数名称、顺序和声明的默认值全部一致；旧绘图参数别名保留。
- 19 组修改前的成功图形参考结果通过图层/坐标比较，包括 10 组普通网络布局与轮廓组合、GO 树图、饼图随机布局、标识列之前的数字元数据和不含 Modularity 列的饼图。修复过程中独立审阅发现的饼图 RNG 顺序差异已通过失败测试复现并修复。
- 图形快照测试仅在记录的 R、依赖版本和架构下运行，以免依赖升级或平台布局浮点差异被误判为包回归；其他环境仍运行数值参考与接口测试。
- 64 个布局入口在适配的测试图上均完成实际渲染、有限坐标和同种子复现检查。LGL 的断开图提示和某个相邻布局的自动 k_nn 重试提示仍为已知行为，不能据此声称所有图形和所有输入均被穷尽验证。

## 错误修复与必要的数值变化

- 双矩阵按样本 ID 对齐，多矩阵无向边不再重复相加；合法的中心化零和变量不再被删除。
- 显式无权中心性不再隐式读取边权。加权路径使用关联强度的倒数，而谱中心性使用强度本身。网络与攻击分析的路径指标统一使用无权拓扑定义；既有二值自然连通度保持不变。
- SparCC 的 proc 校正生效，igraph 构建器保留符号并用幅度聚类，邻接导出使用文档声明的权重，全等非零共识排名不再抹除全部边。
- RMT 退化评分、非均匀攻击曲线面积、Mantel 块索引与控制矩阵、press 标签对齐和单次 SparCC 重采样维度错误均有回归测试。
- mantel_pairwise 现在按声明执行 alternative，包括默认 two.sided；与过去始终使用 greater 尾部相比，其 p 值会改变。块级 Mantel 函数保留原有 greater 尾部定义。
- GO/pie 专用输入不再被强制要求模块字段；既有成功输入的绘图准备顺序、原生布局后端、样式和种子结果得到保留。专用 return_layout 修复为文档约定的具名列表。

所有必要数值变化均写入 NEWS。未变更依赖、导出列表、包版本号、C++ 算法、数据集或布局算法；本轮没有发布或合并。

## 验证证据

修改前完整基线为 112 个测试块、330 项通过断言。修改后的完整 NOT_CRAN 测试为 149 个测试块、609 项通过断言，0 failure、0 error、0 skip；仅保留原有 vegan rarefaction 测试提示 1 条。

本机日志目录：`/tmp/ggnetview-compatibility-20261116-YrAS7q/`。其中 `final-tests.log/csv` 保存完整结果；各组 red/green 日志记录先失败后修复过程；`layout-results.csv` 保存布局结果。`network-contract.log` 记录串行与实际双 worker 拓扑结果相同、RNG 与 future 策略恢复；`rmt-baseline.log` 记录非退化 RMT 完整返回对象与修改前完全相同；`statistical-baseline.log` 记录默认 R=20 SparCC 数值保持一致。

源码包内 134 个 R 源文件逐字节核对为当前 worktree 版本，包含 8 篇构建完成的 vignette HTML，不包含 .git 指针或 REPORT.txt。构建初检发现的 worktree .git 指针已加入 .Rbuildignore 排除规则。网站输出使用独立临时目录，避免清理项目中保存开发历史的 docs 目录。

最终 `R CMD check --no-manual`（NOT_CRAN=true）为 `Status: OK`，无 ERROR、WARNING 或 NOTE，包含全部示例、测试和 vignette 重新构建。pkgdown 网站构建成功，产物位于临时目录 `site/`，未部署。对应日志为 `final-check-clean.log`、`final-check-clean/ggNetView.Rcheck/00check.log`、`final-build-clean.log` 和 `final-pkgdown.log`。此前源码包的唯一 NOTE 是 worktree 的 .git 指针；排除并重新构建后，最终检查已消除该项。

独立审阅覆盖了构建/图交换、数值/统计和专用绘图路径。审阅指出的饼图构造器顺序扩展已撤回，保持原生布局后端；旧饼图 RNG 与最小可用 schema 的兼容性差异均已修复并加入修改前参考测试。

## 适用范围

实测环境为 macOS arm64、R 4.6.1。没有把本地检查等同于 Windows、Linux OpenMP、最低 R 版本、远程 GitHub CI 或客户生产环境的验收。原有 singleton 攻击子图某些指标为 NaN 的行为不在本轮审查问题范围，保持原状。

REPORT.txt 及原审查材料仅留本地，Git 排除规则与提交清单会分别核验。原始 main 目录的 .omc 内容修改和文件可执行位变化未纳入本分支。
