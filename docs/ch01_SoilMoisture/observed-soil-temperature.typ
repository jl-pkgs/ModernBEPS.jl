// 在 BEPS.jl 根目录运行：
// typst compile --root . docs/ch01_SoilMoisture/observed-soil-temperature.typ
#set document(title: "BEPS 观测土温驱动下的土壤冰比例诊断")
#let ink = rgb("192a32")
#let muted = rgb("435867")
#let teal = rgb("12635d")
#let rust = rgb("a04322")
#let thin = .45pt + rgb("829498")
#set text(font: ("Times New Roman", "Songti SC"), size: 11.2pt, lang: "zh", fill: ink)
#set page(paper: "a4", margin: (x: 20mm, top: 20mm, bottom: 19mm),
  header: [
    #set par(first-line-indent: 0pt)
    #set text(size: 8.8pt, fill: muted)
    #text(fill: teal, weight: "bold")[观测土温驱动下的土壤冰比例诊断] #h(1fr) BEPS / ChinaFlux
    #v(-3pt)
    #line(length: 100%, stroke: thin)
  ],
  footer: [
    #set par(first-line-indent: 0pt)
    #set text(size: 8.8pt, fill: muted)
    #line(length: 100%, stroke: thin)
    #v(-3pt)
    #align(right, context counter(page).display("1 / 1", both: true))
  ],
)
#set par(justify: true, leading: .8em, spacing: 1em, first-line-indent: (amount: 2em, all: true))
#set heading(numbering: "1.1")
#show table: set par(first-line-indent: 0pt, justify: false, leading: .42em)
#show table: set text(size: 10pt)
#set table(inset: (x: 4.5pt, y: 5pt), stroke: none)

= 为什么土温升到 15 ℃，土里还留着冰？

*指定土温后，冰比例应由当时的土温和有无水分决定，不能只在土温过零时更新。* 旧方案把求解土温时的相变算法用于观测土温，导致持续正温时可能残冰，持续负温时可能冻结不足。冰水分配又影响热导率和体积热容，因而必须在计算这两个量之前更新。

*旧方案：过零时才折算潜热。* 设 $T$ 为本步土温（℃），$θ$ 为体积总含水量（m³~m⁻³），$f$ 为冰占总水量的比例（`ice_ratio`，无量纲）。从非负温转为负温或从非正温转为正温时，旧方案用偏离冰点的显热折算相变量，冻结取正、融化取负，并把 $f$ 限制在 0 至 1 之间：
$ abs(Δ f) = (C_v abs(T - 0 "℃"))/(ρ_w L_f θ) . $

其中 $C_v$ 为体积热容（J~m⁻³~K⁻¹），$ρ_w=1000$~kg~m⁻³，熔化潜热 $L_f=3.34×10^5$~J~kg⁻¹。求解土温时，相变可将温度拉回冰点；指定土温时则保留观测值。若一次过零只融化了部分冰，下一步即使更暖，前后均为正温也不会再融冰。连续负温下同理。

*新方案：逐层诊断。* 当 $θ>0$ 时，沿用 `get_ice_ratio(T) = clamp(-T, 0, 1)`，其中 $T$ 取摄氏温度数值。−1~℃及以下全冻，0~℃及以上无冰，两者之间线性过渡；$θ=0$ 时一律取 $f=0$。这是经验关系，不以相变潜热修正观测土温，也不保证能量闭合。

== 观测值在何时生效？

`simulate` 按小时读取观测矩阵（层 × 小时）。给定 `SM_obs` 时写入 $θ$ 并重算压力水头 $ψ$（cm）；给定 `TS_obs` 时写入 `Tsoil_c`，随后 `inter_prg_jl` 在首个子步前同步 `Tsoil_p` 并诊断 $f$。这样，地表能量平衡从首个子步起就用新的冰比例计算热导率 $κ$ 和 $C_v$。

指定土温时，地表能量平衡给出地表热通量，土壤热步只计算层间和底部热通量（W~m⁻²），不推进土温。若水分求解改变了 $θ$，则在水步后重新诊断 $f$，使干层无冰、复湿层按当前温度分配冰水。若指定了含水量，水步仍分配地表余水，但跳过土壤输水求解。

#align(center, text(size: 10pt, weight: "bold")[表 1　四种观测组合下的土壤水热求解与冰比例更新])
#table(columns: (23mm, 23mm, 1fr, 1.65fr), align: (center, center, left, left),
  table.hline(stroke: .85pt + ink),
  [`SM_obs`], [`TS_obs`], [土壤水热求解], [冰比例更新时机],
  table.hline(stroke: thin),
  [无], [无], [求解水分和土温], [热步计算相变，水步后换算一次],
  [有], [无], [只求解土温], [读入含水量时换算一次，热步计算相变],
  [无], [有], [只求解水分], [首个子步前诊断，水步后重新诊断],
  [有], [有], [两者均由观测指定], [每小时首个子步前诊断，子步内保持不变],
  table.hline(stroke: .85pt + ink),
)

== 未指定土温时，为什么只换算一次？

模型假定输水不搬运冰。对厚度 $Δ z$（m）固定的土层，输水前后的冰储量 $ρ_w Δ z θ f$（kg~m⁻²）应保持不变，但冰量不得超过剩余总水量。下标 0 和 1 分别表示含水量更新前后，则
$ f_1 = cases(min(1, (θ_0 f_0)/θ_1) quad & θ_1 > 0, 0 quad & θ_1 = 0.) $

例如 $θ$ 从 0.30 增至 0.40，$f$ 从 0.50 降至 0.375，更新前后 $θ f$ 均为 0.15。若像 C 实现那样在热步再稀释一次，$f$ 就会误降至 0.28125，未发生融化却损失了四分之一的冰。因此不能把 C 的冰比例当作物理基准。

#pagebreak()
= 四小时对照：过零后继续升温

*旧方案在首次转暖后仍有 32.071% 的水以冰存在。* 表 2 的旧方案取自本次修改前的 Julia 工作树：已修复冰储量重复换算问题，但指定土温时仍按过零热量公式更新冰比例。各层共用同一组逐时观测，含水量固定为 0.40~m³~m⁻³。新方案在 −2~℃时判为全冻，转暖后不再残冰。分别取 3600~s 和 360~s 子步（每小时 1 步和 10 步），两次得到的首层结果相同。

#align(center, text(size: 10pt, weight: "bold")[表 2　首层逐时冰比例与新方案的热导率、体积热容])
#table(columns: (1fr, 25mm, 25mm, 25mm, 25mm), align: (left, right, right, right, right),
  table.hline(stroke: .85pt + ink),
  [时刻], [03:00], [04:00], [05:00], [06:00],
  table.hline(stroke: thin),
  [观测土温（℃）], [−2], [5], [5], [15],
  [#text(fill: rust)[*旧方案冰比例*]], [0.41197], [0.32071], [0.32071], [0.32071],
  [#text(fill: teal)[*新方案冰比例*]], [1], [0], [0], [0],
  [新方案 $κ$（W m⁻¹ K⁻¹）], [3.52762], [2.03612], [2.03612], [2.03612],
  [新方案 $C_v$（MJ m⁻³ K⁻¹）], [1.94213], [2.78613], [2.78613], [2.78613],
  table.hline(stroke: .85pt + ink),
)

*手算旧方案。* 首层含水量为 0.40~m³~m⁻³ 时，$C_v ≈ 2.78613 - 0.844 f$（MJ~m⁻³~K⁻¹），全部水冻结或融化所需的潜热为 $ρ_w L_f θ=133.6$~MJ~m⁻³。读入含水量后，冰比例由 0.50 降至 0.375。首次过零的起点是 `Tsoil_c`（10~℃），而非 `Tsoil_p`（−10~℃）。前两小时分别为
$ f_(03) &≈ 0.375 + 2.46963 × 2 / 133.6 ≈ 0.41197, \
  f_(04) &≈ 0.41197 - 2.43843 × 5 / 133.6 ≈ 0.32071. $
后两小时均未过零，缩短子步也不会再触发融化。本例检验的是温度与冰比例是否一致，不能据此推断站点通量模拟精度有所提高。

== 复现与回归检查

在 BEPS.jl 根目录以 `julia --project=.` 运行下列代码。气象输入依次为短波和向下长波辐射（W~m⁻²）、气温（℃）、相对湿度（%）和风速（m~s⁻¹）；叶面积指数为 3~m²~m⁻²。

#block(width: 100%, fill: rgb("f2f6f5"), inset: 8pt)[
  #set par(first-line-indent: 0pt, leading: .42em)
  #show raw: set text(font: "Menlo", size: 8.8pt)
  ```julia
  using BEPS, Dates
  ps = ParamBEPS(25, 4)
  state, _ = setup(ps; Ta=10.0)
  state.θ .= 0.30
  state.ice_ratio .= 0.50
  state.Tsoil_p .= -10.0
  met = MetSeries(; ntime=4)
  for i in 1:4
      met[i] = Met(Rs=400.0, Rln_in=340.0, Tair=10.0, RH=50.0, Uz=2.0)
  end
  times = range(DateTime(2010, 6, 21, 3); step=Hour(1), length=4)
  SM_obs = fill(0.40, ps.N, 4)
  TS_obs = repeat([-2.0 5.0 5.0 15.0], ps.N, 1)
  for kstep in (3600.0, 360.0)
      _, _, states, _ = simulate(met, [3.0], times; ps, state, SM_obs, TS_obs,
          kstep, VARS_STATE=[:ice_ratio, :κ, :Cv])
      (; ice_ratio, κ, Cv) = states.vectors
      @show kstep ice_ratio[:, 1] κ[:, 1] Cv[:, 1] ./ 1e6
  end
  ```
]

#set text(size: 9.6pt, fill: muted)
#set par(first-line-indent: 0pt, leading: .5em, justify: false)
*实现。* `src/beps_modern.jl`、`src/inter_prg.jl`、`src/surface_temperature.jl`；`src/SoilPhysics/` 下的 `SoilPhysics.jl`、`UpdateHeatFlux.jl`、`UpdateSoilMoisture.jl`。

*回归。* `test/test-beps_modern.jl` 另用三小时算例检查分层土温、热属性、干湿转换和重启。\
`test/modules/test-Soil.jl` 分别核对无相变层的冰储量和首层部分融化时的显热、潜热收支。
