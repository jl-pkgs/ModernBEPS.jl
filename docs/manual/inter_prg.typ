// typst compile docs/manual/inter_prg.typ
#set document(title: "BEPS 逐时模拟：输入、过程选项与输出")
#let ink = rgb("192f38")
#let accent = rgb("066b65")
#let pale = rgb("edf6f4")
#let rule = .45pt + rgb("b2c8c7")
#set text(font: ("Libertinus Serif", "Songti SC"), size: 11.5pt, lang: "zh", fill: ink)
#set page(paper: "a4", margin: (x: 19mm, top: 20mm, bottom: 19mm),
  header: [#text(fill: accent, size: 9pt)[BEPS.jl #h(4pt) / #h(4pt) 逐时模拟参考手册] #h(1fr) `inter_prg_jl`],
  footer: [#line(length: 100%, stroke: rule) #text(size: 9pt)[过程选项与边界条件] #h(1fr) #context counter(page).display("1 / 1", both: true)])
#set par(justify: true, leading: .62em)
#show raw: set text(font: ("Menlo", "DejaVu Sans Mono"), size: .80em)
#show raw.where(block: true): it => block(width: 100%, inset: 8pt, fill: pale, radius: 3pt, it)
#show heading: set text(font: ("Hiragino Sans GB", "Libertinus Serif"), fill: accent)
#show heading.where(level: 1): set text(size: 18pt)
#show heading.where(level: 2): set text(size: 12pt)
#let note(body) = block(width: 100%, inset: 8pt, fill: pale, stroke: (left: 2pt + accent), body)
#let fields(..cells, label: [参数与默认值], width: 55mm) = {
  set text(size: 11pt)
  set par(leading: .67em)
  table(columns: (width, 1fr), align: (left, left), inset: (x: 5pt, y: 7pt),
    stroke: (x, y) => (bottom: rule), fill: (_, y) => if y == 0 {pale},
    table.header(label, [含义、单位与使用条件]), ..cells)
}

= 逐时模拟：从哪里设置参数

常规试验用 `simulate`。把同一试验内固定的过程选项按六组传入，把逐时气象、逐日植被和观测序列留在入口。率定参数仍归 `ps`，不要把植被参数或状态变量混入过程开关。

== 一个可直接运行的算例

```julia
using BEPS, Dates
state, ps = setup("CRO", "loam"; Ta=20.0, Tsoil=18.0, θ0=0.30)
met = MetSeries(; ntime=1, Rs=[500.0], Rln_in=[330.0],
    Tair=[22.0], RH=[65.0], Prcp=[0.0], Uz=[2.0])
dates = [DateTime(2020, 6, 21, 4)]
lai = [2.0]

flux, et, states, caches = simulate(met, lai, dates;
    ps, state, lon=120.0, lat=35.0, kstep=360.0,
    iteration=(maxn=40,),
    radiation=(solar_midpoint=true, conserve_shortwave=true),
    aerodynamics=(couple_momentum=true,),
    canopy=(canopy_air_node=:implicit, ground_skin=:coupled),
    soil=(snow_phase=true,),
    output=(mean_fluxes=true,))
```

#note[以上是联立求解示例，并非默认配置。仅传 `ps`、`state` 和站点坐标即可运行默认方案。单字段命名元组需保留末尾逗号，如 `iteration=(maxn=40,)`。]

== 六组选项与读取顺序
#fields(label: [组名], width: 40mm,
  [`iteration`], [温度迭代次数、收敛阈值与松弛；见第 3 页。],
  [`radiation`], [太阳位置、短波分配和长波传输；见第 3 页。],
  [`aerodynamics`], [动量稳定度、冠层和地表阻力；见第 4 页。],
  [`canopy`], [空气节点、地表、叶温与光合耦合；见第 4 页。],
  [`soil`], [深层热边界、积雪相变、蒸发与水分胁迫；见第 5 页。],
  [`output`], [通量汇总、感热诊断和回调；见第 6 页。],
)

在 Julia 中查看 `BEPS.STEP_DEFAULTS`。`kw...` 仅用于兼容旧选项，不是可任意添加字段的容器。旧式 `maxn=40` 等平铺写法仍有效。同一字段不得既平铺又分组；拼写错误、错组或互斥设置会在进入小时循环前报错。

#pagebreak()
= 逐时输入与状态传递

`simulate` 复制初始状态，在循环外准备方案，每小时将气象、叶面积和边界条件传给 `inter_prg_jl`。单步接口则直接更新传入的状态、输出和缓存，不复制，也不返回新的状态对象。

== 单步调用的 12 个位置参数
```julia
# 续用上一页的 met、ps 和 state，运行一个小时。
jday, hour = dayofyear(dates[1]), Dates.hour(dates[1])
lon, lat, Ω = 120.0, 35.0, ps.veg.Ω
forcing = Met()
fill_met!(forcing, met, 1)
mid_flux, mid_ET, cache = BEPS.Flux(), BEPS.ETFlux(), BEPS.LeafCache()
BEPS.inter_prg_jl(jday, hour, lon, lat, lai[1], Ω, forcing,
    ps, deepcopy(state), mid_flux, mid_ET, cache; pressure=101.325)
```
#fields(label: [按调用顺序排列], width: 45mm,
  [`jday`、`hour`], [年内日序 `Int`（1–366）和 UTC 整点 `Int`（0–23）。旧版 `beps_main` 为对照 C 程序，仍按 1–24 计时。],
  [`lon`、`lat`], [经纬度（°），东经、北纬为正；`simulate` 默认 120°E、20°N，应换成站点实值。],
  [`lai`、`Ω`], [当日上层叶面积指数（m² m⁻²）和聚集指数（0 到 1，不含 0）。每 24 条记录对应一个 LAI 日。`simulate` 接收逐日 `lai`；`clumping` 省略时取 `ps.veg.Ω`。],
  [`forcing`], [单小时 `Met`：入射短波 `Rs`、长波 `Rln_in`（W m⁻²），气温 `Tair`（°C），相对湿度 `RH`（%），降水 `Prcp`（mm h⁻¹），风速 `Uz`（m s⁻¹）。批量入口用 `MetSeries`。],
  [`ps`、`state`], [`ParamBEPS` 提供植被、土壤水力和热力参数；`StateBEPS` 保存分层水热状态、积雪和截留等。逐小时连续传递同一状态。],
  [`mid_flux`、`mid_ET`], [`Flux` 保存本小时碳、水、能量汇总；`ETFlux` 保存蒸散与感热分量。下一小时会覆盖，应先保存结果。],
  [`cache`], [`LeafCache` 保存上下层阳叶、阴叶的温度、导度、辐射和光合中间量。单次模拟内复用，不跨并行站点共享。],
)

== 随小时或日期变化的 4 个关键字
#fields(width: 49mm,
  [`pressure` = `101.325`], [地面气压（kPa）。单步传标量；批量可传标量或等长逐时向量，范围 20–120 kPa。],
  [`sai` = `nothing`], [茎面积指数（m² m⁻²）。单步传上下层二元组；批量传逐日二元组向量。默认各层最大 LAI 的 20%。],
  [`couple_root_stress`\ `false`], [是否用补偿吸水权重计算冠层胁迫。批量入口用逐日 `root_stress_mask`，需同时设置 `root_availability`。],
  [`pond_capacity` = `0.0`], [地表蓄水容量（m）。正值时优先蓄存未入渗水，只排溢流。批量入口用以 mm 为单位的 `ponding_mm`，见第 5 页。],
)

#pagebreak()
= 数值迭代与辐射

小时内先分子步，再在每个子步求冠层能量平衡。*增加子步数和增加迭代次数不是同一件事。* 前者改变水热过程的时间分辨率，后者主要影响非线性方程的收敛。

== 时间步长与 iteration

`kstep` = `360.0` 是顶层时间步长（s），默认每小时 10 个子步，取值须大于 0 且不超过 3600。均值输出与自动灌溉要求子步恰好覆盖一小时。其他模式按 `round(Int, 3600 / kstep)` 取整，建议统一使用能整除一小时的值。

#fields(
  [`atol` = `0.02`], [温度收敛阈值（°C）。检查四类叶温和参与迭代的地表温度；启用空气节点后还检查气温和水汽压变化（小于 0.0001 kPa）。],
  [`maxn` = `10`], [每个子步最大迭代次数。达到上限仍未收敛时，退回与辐射和导度一致的上次状态。联立方案可从 40 次开始，结合回调检查。],
  [`relaxation` = `0.5`], [无量纲松弛因子。用于空气节点、隐式叶温、取消旧边界后的顺序叶温更新和 `:relaxed` 感热诊断。一般取大于 0 且不超过 1。],
  [`max_temperature_step`\ `5.0`], [松弛前单次温度改变量上限（°C）。例如候选增温 8 °C，限为 5 °C，再乘 0.5，实际升温 2.5 °C。],
  [`legacy_temperature_bounds`\ `true`], [保留相对空气温度 −3 至 +5 °C 的叶温限制。关闭后仍有步长限制；旧式有界顺序更新不做额外松弛。],
)

== radiation
#fields(
  [`solar_midpoint` = `false`], [默认用给定 UTC 整点计算太阳位置。若时间戳代表区间起点，设为 `true` 使用半小时后的太阳位置；不移动气象值和 LAI 日界。],
  [`conserve_shortwave`\ `false`], [将直射和散射短波在上下层冠层与地表之间统一分配。默认沿用旧方案。],
  [`scatter_shortwave`\ `false`], [在层内重新分配截获的直射辐射；开启时自动采用短波守恒分配，不需要再开上一项。],
  [`longwave_transfer`\ `:legacy`], [`:legacy` 沿用原长波分配。`:leaf` 按绿叶面积、`:plant` 按含茎的植物面积计算衰减；两者均考虑层间反射。],
  [`couple_ground_longwave`\ `false`], [默认以气温代表地表长波辐射温度。开启时采用上一子步的地表温度；若地表也联立，则在迭代内反馈更新。],
)

#pagebreak()
= 空气动力与冠层耦合

`aerodynamics` 决定热量和水汽沿路径传输的阻力；`canopy` 决定求解哪些温度和水汽压。`kB_inv`、`rb_scale`、`ra_g_min` 和 `b_free` 是可率定的物理参数，仍在 `ps.veg` 中设置。

== aerodynamics
#fields(width: 69mm,
  [`canopy_aerodynamic_resistance_share`\ `0.0`], [无量纲，范围 0–1。按面积指数的该次幂分摊空气动力导度。0 沿用逐叶算法，非零时不能再开启空气节点。],
  [`couple_momentum` = `false`], [联立修正摩擦速度与莫宁–奥布霍夫稳定度；叶片边界层阻力仍采用中性风廓线。],
  [`secant_momentum` = `false`], [用有界割线步抑制感热与稳定度之间的振荡；只在开启动量耦合且空气节点为 `:implicit` 时有效，并额外检查感热残差。],
  [`ground_resistance` = `:total`], [`:total` 对地表到参考高度的总阻力设下限；`:lower` 仅限制下层冠层以下支路；`:series` 将 `ra_g_min`（s m⁻¹）作为附加串联阻力。],
)

== canopy
#fields(
  [`canopy_air_node`\ `false`], [`false` 直接用参考空气；`true` 顺序迭代冠层气温与水汽压；`:implicit` 联立空气节点与四类叶温。后两者都会影响实际通量和后续土壤状态。],
  [`heat_node`\ `:overstory`], [共同交换节点的位置。可取上层 `:overstory`、下层 `:understory`、层间阻力中点 `:midpoint` 或按分布热源求平均的 `:distributed`。非默认值需要联立地表或共享感热诊断。],
  [`ground_skin` = `false`], [`true` 在无雪时以第一层土壤中心温度闭合表皮能量平衡，不另计表皮热储量。`:coupled` 还将表皮温度和蒸发接入隐式空气节点；有雪时仍用积雪方案。],
  [`couple_leaf_area`\ `false`], [顺序解中，气孔失水按绿叶面积计算，湿表面交换按植物面积计算。隐式解始终作此区分。],
  [`coupled_leaf_gas`\ `false`], [仅用于 `:implicit`。按各叶温计算光合反应，在每类叶片内联立叶表湿度、气孔导度、同化速率与胞间 CO₂ 浓度。],
)
#note[饱和隐式节点将过剩水汽作为液态雾滴，释放凝结热，依次补充上下层截留库；溢出量进入穿透雨。低温下按过冷液滴处理，不另计冻结热。]

#pagebreak()
= 土壤水热、积雪与观测边界

== soil
#fields(
  [`fix_Ta_annual` = `true`], [深层热边界使用 `Ta_annual`；设为 `false` 改用逐时气温。旧平铺名 `fix_annual_Ta` 现映射至本项，不再被忽略。],
  [`fix_snowpack` = `true`], [在子步之间保留雪密度。关闭时每个子步开始前将雪密度清零，仅用于复现旧 C 对照，不是关闭雪过程。],
  [`snow_phase` = `false`], [`true` 对厚度超过 2 cm 的雪层显式结算相变潜热，保留融雪后的温度。`:conductive` 在雪深超过 5 cm 时还对雪–土界面使用一致的导热通量。],
  [`soil_evap_fc` = `nothing`], [表层田间持水量（m³ m⁻³）。指定后按有效水分比例而非饱和度计算裸土水汽阻力，不改变根系胁迫。],
  [`field_capacity`\ `nothing`], [各层共用的田间持水量（m³ m⁻³）。默认用基质势；指定后从萎蔫点到一半有效水量线性恢复。两种持水量设置均需高于对应萎蔫点且不超过饱和含水量。],
)

== 求解器与边界条件
#fields(width: 52mm,
  [`SolveSM_fn`\ `SolveSM_BonanConservative`], [顶层土壤水求解器。默认按界面通量更新储量，入渗时内部步长不超过 30 s。初始超饱和水向上回流；整柱供水不足时抛出 `DomainError`。`SolveSM_Bonan` 复现旧压力步，`SolveSM_BEPS` 为原显式零底排方案。],
  [`root_availability`\ `nothing`], [传 `BEPS.root_availability(ps)`，按各层有效水分重新分配蒸腾吸水量；不分配裸土蒸发。是否也改变胁迫由每日掩码控制。],
  [`Ta_annual` = `10.0`], [仅单步接口直接设置，单位 °C。`simulate` 自动取整段驱动气温的平均值；输入不足一年时并非气候年均值。],
  [`fix_sm` = `false`], [单步固定含水量，跳过土壤水求解器。`simulate` 传 `SM_obs`（m³ m⁻³）触发，并按观测更新水势。],
  [`fix_Tsoil` = `false`], [单步固定分层土温并诊断冰比例。`simulate` 用 `TS_obs`（°C）触发。两种观测矩阵均按土层 × 小时排列。],
)

== 稻田蓄水与自动灌溉
`ponding_mm` 每个 LAI 日给一条 `(trigger=10.0, target=30.0, capacity=50.0)`，单位 mm。首小时无雪且表土温度大于 0 °C 时，低于触发值才补至目标。`simulate` 不自动灌溉；`simulate_site` 对未指定含水量的 Bonan 农田站（`CRO_`）默认自动灌溉。传 `irrigate=false` 后方可另设蓄水规则。

#pagebreak()
= 输出、诊断与结果核查

== output
#fields(
  [`mean_fluxes` = `false`], [默认按最后一个子步的速率换算小时量。开启后等权平均各子步辐射、感热、潜热、水汽和碳通量；状态、缓存和 `inf` 仍保留末值。],
  [`gross_gpp` = `false`], [默认报告非负净同化量；开启后报告加回叶片呼吸的总同化量。气孔计算仍依赖净同化。],
  [`shared_heat_diagnostic`\ `false`], [要求 `canopy_air_node=true` 或 `:implicit`。用共享空气节点重算输出感热，不回写状态、ET、GPP 或净辐射，不重复结算凝结水。],
  [`leaf_heat_response`\ `:fixed`], [仅共享诊断可改。`:fixed` 固定叶温；`:relaxed` 或 `:full` 作一次松弛或完整线性修正；`:moist` 联立四类叶温与空气温湿度，并固定地表蒸发率。],
  [`heat_observer`\ `nothing`], [`f(snapshot)` 接收不可变快照。默认每小时末子步调用一次，`mean_fluxes=true` 时每个子步都调用。可读 `n_iter`、`converged`、`Tcan`（°C）、`ecan`（kPa）和 `H_cond`（W m⁻²）。],
  [`soil_observer`\ `nothing`], [`f(state, dt_seconds)` 在每个土壤子步完成、地表蓄水分配后调用，不含求解器内部细分步。只读取所需数值，不修改或保留状态引用。自动灌溉量不含在 `state.inf` 中。],
)

== 跟踪未收敛子步
```julia
failed = Ref(0)
observe = x -> (failed[] += !x.converged)
flux, et, states, caches = simulate(met, lai, dates;
    ps, state, lon=120.0, lat=35.0,
    canopy=(canopy_air_node=:implicit,), iteration=(maxn=40,),
    output=(mean_fluxes=true, heat_observer=observe))
@show failed[]
```

== 区分诊断值与模型状态
`H_leaves` 和 `H_surface` 分别表示叶片与地表的感热，`H_cond` 是空气节点凝结放热。联立无雪地表时，可用三者之和对照 `H_can_air`，检查空气节点热量平衡。未联立地表时，比较前应去掉地表感热。`Ho`、`Hu`、`Hg` 则是写入结果的分量，开启共享诊断后才有 `H_top`。

`flux.SH`、`flux.LH` 和 `flux.Net_Rad` 为 W m⁻²，`flux.GPP` 为每小时 g C m⁻²。`et.Trans` 和 `et.Evap` 为每小时 mm，蒸散分量为 kg m⁻² s⁻¹。`VARS_STATE` 和 `VARS_CACHE` 在 `simulate` 入口选择保存字段，不控制计算过程。

#note[水量核查应按子步积分。例如 `state.inf` 的单位为 cm h⁻¹，每个子步的净入渗量为 `state.inf * dt_seconds / 360` mm；负值表示回流。不要用小时末的入渗率代替整小时积分。]
