# ggNetView 维护指南

公开函数保留原来的参数、默认值和返回结构。新增选项时，先判断它影响坐标、图层还是统计量，再修改对应的共享函数。内部函数使用 `.ggnv_` 前缀，不需要导出。

## 绘图

| 维护任务 | 主要文件 | 需要保留的行为 |
| --- | --- | --- |
| 增加布局 | `R/create_layout_*.R`、`R/layout_controls.R` | 构造函数接收当前布局适用的选项。按节点计算的坐标应随节点 ID 保留。 |
| 调整模块位置 | `R/layout_dispatch.R` | 单图和多图共用布局调用和模块分配。只在相邻槽位不足时增大 `k_nn` 重试。 |
| 固定多组坐标 | `R/layout_reference.R`、`R/layout_reuse.R` | 先按节点 ID 对齐。保留参考图的范围，避免子图自动放大。 |
| 修改单图的边、点和图例 | `R/ggnetview_layers.R` | 区分固定值和列映射。保留点形状对填色的限制、不同图层的独立色标和参考图配色。 |
| 修改模块标签和轮廓 | `R/module_labels.R`、`R/ggnetview.R` | 外部标签的位置与坐标范围一起计算。`above` 使用模块上方的标题。隐藏标签时，图例仍使用同一套模块命名规则。 |
| 修改多网络间的连线 | `R/multi_link_data.R`、`R/multi_link_geometry.R`、`R/multi_link_layers.R` | 分别负责匹配、路径计算、绘图。比较顺序决定未命名样式的对应关系。 |
| 修改按画布尺寸避让的逻辑 | `R/layout_auto.R` | 渲染时同步调整边、轮廓和跨图连线。还需检查密度图复用的坐标。 |

`drop_others` 在布局计算前删除节点，`hide_others` 在布局后控制显示。两者会得到不同的坐标。验证时应同时检查 `return_layout = TRUE` 返回的数据和实际渲染图。用户可以给节点添加任意属性，使用 dplyr 时要避免同名列遮蔽局部参数。

## 拓扑与组间比较

- `R/topology_fit.R` 统一单图和列表输入、矩阵处理及种子偏移。`get_network_topology()` 和 `get_network_topology_parallel()` 共用这条路径。
- `R/topology_metrics.R` 集中计算 24 项指标、节点移除曲线和随机图对照。信息中心性和脆弱性复用同一组逐节点移除结果，分别取和与最大值。修改时保留公开结果中的原始列名及顺序。
- `R/topology_resampling.R` 直接复用每次拟合的边和变换后的矩阵。稳定性与差异拓扑调用同一套目标指标计算，跳过随机图对照。保持加权和非加权移除模拟的顺序，才能在固定种子下复现结果。
- `R/differential_internals.R` 负责样本 ID 对齐、置换枚举和多重检验校正。效应方向由用户指定的组序决定。无有效置换时，拓扑检验返回 `NA`，可估计边在蒙特卡洛检验中保留加一校正。

## 回归检查

在包根目录运行以下 R 代码。第一步检查共享函数的边界情况，第二步运行全包测试。

```r
devtools::test(filter = "module-label-geometry|multi-link-geometry|topology-shared-engine|differential-shared")
devtools::test()
```

并行验证时先把当前源码安装到独立的 R 库，并确保工作进程加载该库。对照旧版时固定 R 和依赖版本、随机种子、输入数据以及绘图设备尺寸。

## 帮助文档

函数参数与示例写在 `R/` 中的 roxygen2 注释里，通过 `devtools::document()` 生成 `man/*.Rd`。R 中可用 `?ggNetView` 查看。教程放在 `vignettes/`，网站导航和函数分组由 `_pkgdown.yml` 管理。新增公开函数时还要检查它在网站的 Reference 目录中是否可见。

网站首页沿用 README 里的相对链接。`pkgdown/assets/NEWS.html` 将读者带到站内的 `news/index.html`。`pkgdown/assets/DESCRIPTION` 是指向包根目录文件的符号链接，构建时会复制当前版本的依赖清单。构建网站的工作区需要保留该链接，发布前可对比输出目录的 `DESCRIPTION` 与包根目录文件。

独立的 [ggNetView 用户手册](https://jiawang1209.github.io/ggNetView-manual/) 由另一个 bookdown 项目维护。修改包内帮助或重建 pkgdown 网站不会同步更新该手册。
