# RangeBuilder.jl

RangeBuilder.jl 是用于 alpha-hull 几何计算、物种分布范围构建和空间丰富度分析的高性能 Julia 包。其 alpha-hull 核心通过 MiniQhull.jl 使用 Qhull 三角剖分。

## 安装

```julia
using Pkg
Pkg.add(PackageSpec(
    url="https://github.com/wyx619/RangeBuilder.jl",
    rev="NativeJulia",
))
```

## 快速开始

```julia
using RangeBuilder

points = [
    116.0 39.0
    116.5 39.0
    116.4 39.4
    116.1 39.3
]

hull = ahull(points; alpha=0.7)
polygon = ah2polygon(hull)
inside = inahull(hull, [116.2 39.2; 118.0 40.0])

range = getDynamicAlphaHull(
    points;
    fraction=0.95,
    partCount=3,
    buff=1_000,
    clipToCoast=:terrestrial,
)

range.alpha
range.hull
```

输入是 `n x 2` 矩阵，列顺序为 `(longitude, latitude)`。`buff` 的单位是米。返回值包含实现 GeoInterface 的多边形或多多边形，以及最终选择的 alpha 标签。

## 性能优化

alpha-hull 构建使用 Qhull 三角剖分。动态 alpha 搜索会在同一次搜索内复用成功的
三角剖分，并提供重复点和退化几何的恢复路径。恢复过程只可能随机打乱行顺序，
不会扰动坐标，因此退化输入的结果可能因调用而异。

范围工作流则针对其余空间热点优化：

- CEA prepared-land `covers` 会让完全在陆地内的范围跳过 S2 overlay；
- 海岸范围先查询线程本地陆地组件 `STRtree`，再进行局部 S2 overlay；不满足安全条件时自动回退全球 S2；
- worker 复用 PROJ、GEOS、S2 与网格空间索引资源；

在 Rosales 测试集（1,668,820 行、标准化后 965,573 条记录、9,263 个物种）中，
内置工作流使用 8 个 Julia 线程成功完成 **9,263/9,263** 个物种：
`build_ranges=86.162 秒`，总耗时 `94.015 秒`。

## 动态范围 API

```julia
range = getDynamicAlphaHull(
    points;
    fraction=0.95,
    partCount=3,
    initialAlpha=2,
    alphaIncrement=1,
    alphaCap=400,
    buff=10_000,
    clipToCoast=:terrestrial,
)
```

`clipToCoast` 可取 `:no`、`:terrestrial` 或 `:aquatic`。每个物种内部依次进行动态搜索；应用程序可以使用 Julia 线程调度相互独立的物种。

## S2 海岸语义

接受的分布范围先在 Equal Earth 中缓冲，再转换到 WGS84 执行最终地理海岸 overlay。`S2Geography.jl` 使用 Google S2 球面几何执行陆地或海洋裁剪，可处理大圆弧边界、反经线和多组件结果。S2 只用于最终海岸裁剪。高频的 alpha 有效性与出现点覆盖率检查使用更轻量的 GeometryOps 球面谓词；MCH 回退使用专用的球面凸包实现。

## 日期变更线处理

动态 alpha 搜索会在 Delaunay/alpha 构建前，按最大的环形经度空档展开经度。
生成的多边形在 Equal Earth 或 CEA 投影、缓冲和海岸裁剪之前，先拆分到
`±180°` 两侧，避免白令海峡或弗兰格尔岛的局部范围变成环绕全球的窄带。
覆盖率按唯一出现点计算；仅因日期变更线而分开的 Polygon 在 `partCount`
中按一个逻辑部分计数。

## 内置空间数据

包内置 Natural Earth 1:50m 陆地数据，用于离线海岸裁剪和陆地点过滤。可选的范围构建工作流所需的一度网格也以 Julia Serialization（`.jls`）内部资源随包提供。

## 多物种与物种丰富度

包内还提供内置多物种范围工作流，
接受 `DataFrame` 观测表（可用 `CSV.read(path, DataFrame)` 读取）：

```julia
context = prepare_workflow_context()
input = standardize_occurrences(
    df1;
    species=:Accepted_species,
    longitude=:mylongitude,
    latitude=:mylatitude,
    family=:Accepted_family,
    order=nothing,
)
result = build_species_ranges(input, context; workers=8)
```

`standardize_occurrences` 会先对经纬度四舍五入，再进行去重。默认保留小数点后
`2` 位；可通过 `coordinate_digits=1`（或其他非负整数）调整精度。去重键为
`(species, rounded_longitude, rounded_latitude)`，后续范围计算也使用四舍五入后的
坐标。`source_rows` 保存每个去重坐标组合首次保留记录在原表中的行号。

它使用包内置的一度网格和 Natural Earth 陆地数据，并启用 CEA
`covers` 快速路径、区域 S2 候选缓存和安全的全球 S2 回退。详见
[`src/workflow/README.md`](src/workflow/README.md)。

每个 `SpeciesRangeResult` 都会保留标准化输入中折叠后的元数据和原始行号。
工作流不负责文件读写；文件读取和结果写出应由应用层完成。

```julia
ranges = (
    species_a=ah2polygon(ahull(points; alpha=0.7)),
    species_b=ah2polygon(ahull(points .+ [0.5 0.5]; alpha=0.7)),
)

stack = rasterStackFromPolyList(ranges; resolution=0.2)
richness = speciesRichness(stack)
```

`rasterStackFromPolyList` 返回 `Rasters.RasterStack`；`speciesRichness` 将其转换为逐网格物种数。包本身不包含绘图后端。

## 坐标质量与国家查询

包提供三个与 R 兼容的出现记录检查工具：

```julia
closestCountry([116.2, 39.2])          # "CHINA"
coordError(["116.20", "39.20"])       # 不确定性，单位米
flipSign([-4.28, -39.98], "Spain")     # 尝试纠正符号
```

`closestCountry` 在包内置的 108,540 个代表点中查找最近点，保留 R 的近似行为，
而不是精确的国家边界包含判断。边界附近可能返回多个国家；公海上的点也会返回
最近代表点对应的国家。`coordError` 根据坐标小数位数推断不确定性，因此需要保留
精度信息时应使用字符输入。`flipSign` 尝试符号变化和经纬度交换，并复用现有
Natural Earth 陆地数据筛选候选坐标。`standardizeCountry`、栅格图例和颜色辅助函数
明确不在移植范围内。

## 外部绘图

多边形输出实现 GeoInterface，可以交给应用程序自己的绘图栈。例如，应用程序可以额外安装 `CairoMakie` 和 `GeoMakie`，再将 `range.hull` 传给 `poly!`。绘图保持在包外，避免批处理和服务器环境被迫安装图形后端。
