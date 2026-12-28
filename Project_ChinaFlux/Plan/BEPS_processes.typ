#set document(title: "BEPS 过程改动验收补篇：从茎面积到土壤水分同化")
#let ink = rgb("183344")
#let green = rgb("006b61")
#let muted = rgb("465f6b")
#let rule = rgb("c6d5d9")
#let pale = rgb("eff5f6")
#let sans = ("Arial", "PingFang SC")
#set text(font: ("Times New Roman", "Songti SC"), lang: "zh", size: 11.5pt, fill: ink)
#set par(justify: true, leading: .72em, spacing: .8em)
#set page(paper: "a4", margin: (x: 18mm, top: 20mm, bottom: 19mm),
  header: [
    #set text(font: sans, size: 9pt, fill: muted)
    *BEPS.jl*　/　过程改动验收补篇 #h(1fr) ChinaFlux　·　源码与证据
    #v(3pt)#line(length: 100%, stroke: .5pt + rule)
  ],
  footer: [
    #line(length: 100%, stroke: .5pt + rule)#v(3pt)
    #set text(font: sans, size: 8.5pt, fill: muted)
    *BEPS*　/　比较基准 `ccf6f08` #h(1fr) #context [#counter(page).display()　/　#counter(page).final().first()]
  ],
)
#show heading.where(level: 1): it => block(above: 0pt, below: 9pt)[#text(font: sans, size: 20pt, weight: "bold", it.body)]
#show heading.where(level: 2): it => block(above: 10pt, below: 6pt)[#text(font: sans, size: 12.5pt, weight: "bold", fill: green, it.body)]
#show raw: set text(font: ("Menlo", "PingFang SC"), size: .85em)
#show raw.where(block: true): it => block(width: 100%, fill: pale, inset: (x: 9pt, y: 6pt))[
  #set par(justify: false, leading: .42em)
  #it
]
#show math.equation.where(block: true): set block(above: 4pt, below: 5pt)
#set table(stroke: (x: none, y: .45pt + rule), inset: (x: 5pt, y: 5pt),
  fill: (_, y) => if y == 0 { pale })
#show table: set text(size: 10.5pt)
#show table: set par(justify: false, leading: .48em)
#let cap(body) = block(above: 0pt, below: 5pt)[#text(font: sans, fill: green, size: 9pt, weight: "bold", body)]
#let note(body) = block(above: 5pt, below: 5pt)[#set par(leading: .52em, justify: false); #text(fill: muted, size: 9.6pt, body)]
#let callout(body) = block(width: 100%, inset: (x: 9pt, y: 7pt), fill: pale, stroke: (left: 2pt + green))[
  #set par(justify: false)
  #body
]
#let clip = math.op("clamp")

#cap[总览　/　区分机制核验、观测得分与默认配置]
= BEPS 过程改动验收补篇

*日感热的主要收益仍来自已有冠层方案；后续改动分项有效，但尚无同时稳健改善碳、水、热的证据。* 本篇补验茎面积输入、叶温潜热的面积换算、表土蒸发与根区胁迫、雪相变及导热、分层取水和土壤水分事件同化。以 `ccf6f08` 为比较基准，核对 `src/` 下的过程改动及独立入口 `src/sm_assimilation.jl`；新增过程均需显式开启，默认仍用 `SolveSM_BEPS`。

#callout[
  *22 站*　冠层使 H RMSE 中位数由 33.99 降至 24.05 W/m²；仅换 Bonan 主要降低土壤水分误差，H 增益小，GPP 有 13/19 站的 R² 下降。\
  *五农田*　仅改根汇使 ET NSE 5/5 站提高；诊断性的同步胁迫虽挽回部分碳水技能，临泽、栾城 H RMSE 却上升，句容水账仍亏。\
  *同化两站*　临泽、栾城 ET NSE 均升，H RMSE 分别 22.17 → 21.61、19.01 → 19.07 W/m²。状态补水不是灌溉量，亦非独立 SM 验证。
]

== 快速查证
#table(columns: (1.45fr, 3.5fr),
  [文档／入口], [查什么],
  [`Hs_canopy.typ`], [第 4–5 页：PAI 与短波；第 7 页：冠层空气节点；第 9–10 页：线性叶温响应只诊断 H；第 11–14 页：22 站比较。],
  [`Hs_acceptance.typ`], [§02：默认与兼容性；§05：叶温限幅与无雪表皮；§06：节点守恒与感热诊断；§07：GPP 和小时输出口径。],
  [`Report_China_FluxALL.typ`], [§7.1–7.2：原土水求解器与 Bonan 离散、水账；§7.3–7.5：14 站率定和留年检验，并非本篇三套样本。],
  [本篇源码索引], [#link(<canopy>)[§1 茎面积和叶温]：`beps_modern.jl`、`BEPS_modules.jl`、`inter_prg.jl`；#link(<soil>)[§2 蒸发和胁迫]：`evaporation_soil.jl`、`SoilPhysics/soil_water_factor_v2.jl`；#link(<snow>)[§3 雪]：`snowpack.jl`、`surface_temperature.jl`；#link(<roots>)[§4–5 根汇]：`SoilPhysics/Modules.jl`；#link(<assim>)[§6–7 同化]：`sm_assimilation.jl`。以上均在 `src/`。],
)

#note[H 为感热，LE 为潜热，ET 为蒸散，GPP 为总初级生产力，SM 为体积含水量。NSE 为 $1-"SSE"/"SST"$（SSE 为残差平方和，SST 为观测离均差平方和），MAE 为平均绝对误差，RMSE 为均方根误差。R² 为有符号 Pearson 相关 $r$ 的平方。$Delta$ 一律为候选减同站对照；先逐站作差再取中位数，不等于两组中位数相减。]
#note[22 站、五农田、同化两站分别据 `Project_ChinaFlux/diagnostics/` 下的 `hs_partition_trial_7b91fa/REPORT.md`、`bonan_network/REPORT.md`、`sm_assim_bonan/REPORT.md`。这些目录及历史诊断结果是本机 Git 忽略路径，普通克隆不会取得；本篇不读取它们或任何外部图件即可排版。]

#pagebreak()
#cap[冠层　/　分清绿叶面积与全部植物表面]
= 1　茎面积怎样进入叶片能量平衡？ <canopy>

== `sai`：允许独立的逐日输入，不替用户指定季节曲线
原式把上、下层茎面积全年固定为各自最大绿叶面积的 20%，不能表达收割、枯立物或有实测茎面积时的变化。设 $L_i$ 为绿叶面积指数（LAI），$S_i$ 为茎面积指数（SAI），$P_i$ 为总植物面积指数（PAI），均为 m²/m²；$i=o,u$ 为上、下层：
$ P_i=L_i+S_i, quad S_i^"旧、默认"=0.2 L_(i,max), quad S_i^"指定"=S_i(k), quad k=ceil(h/24). $
$h$ 为从 1 开始的强迫行号：每 24 行沿用同一个 LAI 与 SAI，不按日历日期另配。`simulate(...; sai=[(0.3, 0.0), …])` 接受与 `lai` 等长的逐日二元组向量（上层、下层，通常为 `Float64`）；负值、非有限值或长度不符报错，0 合法，省略或传 `nothing` 保留常量。上层 LAI 的 0.1 下限及下层原有构造规则不变；无林下层时原有 $L_u=0.01$，不是零。只改变 PAI 及其阳面、阴面分配和下游所用面积，不直接重定义绿叶 LAI；夜间阳面为零。

== `couple_leaf_area`：只换算叶温方程里的气孔潜热
每类表面 $j$ 的净辐射 $R_(n,j)$ 与感热按植物面积计，气孔蒸腾却应按绿叶面积计。旧叶温式隐含在茎表面施加气孔耗水。令 $d=T_j-T_a$，$B="VPD"+Delta d$，$X$ 为雨水与雪覆盖分数之和；单位地面积上的方程为
$ P_j R_(n,j) = rho_a c_p [ P_j G_(h,j) d + B/gamma (G_(w,j) A_j + X G_("wet",j) P_j) ], $
$ A_j^"旧"=P_j, quad A_j^"新"=L_j, quad
  G_(w,j)^"叶温"=cases(G_(w,j) L_j/P_j & "当" P_j>0, 0 & "否则"). $
$T$ 为 ℃、温差用 K；$rho_a c_p$ 为湿空气体积热容（J m⁻³ K⁻¹），$G_h,G_w,G_"wet"$ 为导度（m/s），$"VPD"$ 为水汽压亏缺（kPa），$Delta,gamma$ 为饱和水汽压斜率与湿度常数（kPa/K），$R_n$ 按植物面积计（W/m²）。湿表面、感热仍按 PAI；`Gw` 原值、蒸腾输出按 LAI 的做法及冠层湿度节点的面积权重均未重算。`couple_leaf_area=true` 改的是实际叶温迭代，会间接反馈至光合、气孔、长波与土壤耗水，不是 `leaf_heat_response` 的输出诊断。默认 `false`，不改变迭代限幅和不收敛时退回最后一致状态的规则。

#note[源码：`src/beps_modern.jl` · `simulate`；`src/BEPS_modules.jl`、`src/SPAC/lai2.jl` · `lai2!`；`src/inter_prg.jl` · `solve_canopy_energy_balance!`；`src/heat_H_and_LE.jl` · `Leaf_Temperatures_jl`、`transpiration_jl`。]

== 物理核验与站点结果
合成测试确认默认 SAI 与显式填写旧值通量相同；输入 0 与 0.5 的两天，$sum_j(P_j-L_j)$ 相应为 0、0.5。零 SAI 日开启面积换算不改变潜热；有茎、干燥且叶温未触限的单例中，地面积能量余差小于 $10^(-9)$ W/m²。此检验不等于全系统、湿冠层或所有子步闭合。

22 站 `leaf_area` 相对 `canopy`，H RMSE 20/22 站下降，但 ET NSE 16/22 站下降；与 `maxn=50, atol=0.002` 联用后，配对中位 ΔH RMSE 为 −0.773 W/m²，ΔET NSE 为 −0.065，不能称为收敛或综合收益。本机 `Plan/SPAC_coupling.md` 曾在非林地令上层 SAI 为日 LAI 的 20%（LAI 下限 0.1）、下层 SAI 为零，13 站仅 3 站 H 的 $r$ 提高。这不是默认曲线，也没有独立 SAI、叶温及通量分量的同步验证。

#pagebreak()
#cap[土壤　/　两种田间持水量开关改变的是不同过程]
= 2　表土蒸发与冠层胁迫怎样脱钩？ <soil>

== `soil_evap_fc`：只改变裸土表面水汽阻力
旧式把最大蒸发表面导度放在饱和含水量；新式在田间持水量即到达同一上限。用第一层上一子步快照 `θ_prev[1]` 作 $theta_1$，$theta_"res"$、$theta_"sat"$ 是残余（此处分作凋萎代理）及饱和含水量，$F_e$ 是表土田间持水量，量纲均为 m³/m³：
$ r_"soil"=1/G_"soil"=4 exp(8.2-4.2 x), quad
  x_"旧"=theta_1/theta_("sat",1), quad
  x_"新"=clip((theta_1-theta_("res",1))/(F_e-theta_("res",1)),0,1). $
$r_"soil"$ 为 s/m，$G_"soil"$ 为 m/s。$x=0$ 时仍有有限导度，不是零蒸发；$x=1$ 时阻力约 218 s/m。它只经潜热式的分母 $Delta+gamma(1+G_a/G_"soil")$ 影响土蒸（$G_a$ 为地表空气动力学导度，m/s）。积水蒸发和雪升华路径不改；更新二者后仍有水或雪则土蒸为零。`simulate(...; soil_evap_fc=F_e)` 要求 $theta_("res",1)<F_e<=theta_("sat",1)$，否则报错；默认 `nothing`。可用土壤质地表 `θ_vfc`，不自动查表。

== `field_capacity`：替换根区水分胁迫中的水势响应
根区原式在吸力 $s_i=max(-psi_i,0)$ 超过阈值 $s_0=$ `ψ_min` 才开始减弱，二者均为 cm 水柱，$alpha$ 为形状指数。新式以单个田间持水量 $F$ 配合各层 $theta_("res",i)$，在可利用水耗去一半时开始减弱：
$ beta_"旧"=cases(1 & s_i<=s_0, [1+((s_i-s_0)/s_0)^alpha]^(-1) & s_i>s_0), quad
  beta_"新"=clip(2 (theta_i-theta_("res",i))/(F-theta_("res",i)),0,1). $
两式都乘土温因子：$T_i>0$ ℃ 时为 $1-exp(-0.02 T_i^2)$（系数单位 K⁻²），否则为 0。设乘积为 $f_i$、根分数为 $r_i$，正常时按 $w_i=r_i f_i$ 归一、加权 $f_i$ 得冠层胁迫（下限 0.1、入冠层前上限 1）。若 $sum w_i<10^(-6)$，冠层取 0.1；旧式保留上次分配权重，新式回退根分布，均非供水硬约束。`simulate(...; field_capacity=F)` 要求所有层 $theta_("res",i)<F<=theta_("sat",i)$；默认 `nothing`。不改土蒸、持水曲线或求解器。此处凋萎代理不同于 §4 的 Campbell 凋萎点。

#note[源码：`src/inter_prg.jl` · `inter_prg_jl`；`src/evaporation_soil.jl` · `evaporation_soil_jl`；`src/SoilPhysics/soil_water_factor_v2.jl` · `soil_water_factor_v2`。合成测试覆盖蒸发响应单调性与端点、根区可用水比例 0／¼／½／1 时的响应、全干回退和非法阈值。]

== 22 站：表土蒸发增量与感热分配误差不等价
原组 14 站、扩展 8 站，同初值、查表参数、小时 CMFD（含气压、长波内部估算），预热 365 天，按 ChinaFlux Original 评分（H 38,931、ET 38,597、GPP 31,448 站日；GPP 19 站；SM 17 站共 54 个合格深度）。加 `soil_evap_fc` 后，BEPS／Bonan 土蒸配对中位增量为 0.060／0.040 mm/d，但月内分配误差项 $"mean"[(e_D/2)^2]$ 分别增 6.48／3.00 (W/m²)²（$e_D$ 为 H–LE 的模拟与观测异常之差）。单换 Bonan 时，配对中位 ΔH $r$ 仅 +0.00230，ΔET NSE +0.0343，ΔSM RMSE −0.1194 m³/m³（15/17 站下降），GPP R² 有 13/19 站下降（配对中位 −0.00247，剔除任一站后仍为负）。两项同开也仅使 H RMSE 配对中位下降 0.192 W/m²（14/22）；SM NSE 中位仍约 −4.36，六组主试验的 H NSE 中位也均为负。这四格未开 `field_capacity` 或新雪相；另一固定参数试验 `SPAC_coupling.md` 用线性胁迫时，Bonan 的 SM RMSE 中位仅 0.1198 → 0.1194 m³/m³。缺独立土蒸观测，不能以评分归因。

#pagebreak()
#cap[雪　/　同一份能量先决定相变，再按界面通量传热]
= 3　融雪潜热与雪土导热如何入账？ <snow>

== `snow_phase=true`：把候选雪温变成有限的融化或冻结
原式在雪温跨 0 ℃ 且具备相变物质时先钳到 0 ℃，之后另算相变：2–5 cm 使用全雪深，超过 5 cm 用全深热量乘 0.02；均用旧 `cal_melt` 的 $L_f=3.34 times 10^6$ J/kg，不从雪温显式扣除潜热。新式保留子步候选雪温 $T^*$，用与热求解匹配的活跃厚度 $d_a$，按可用雪和积水限制转移：
$ d_a=cases(z_s & 0.02 " m"<z_s<=0.05 " m", 0.02 " m" & z_s>0.05 " m"), quad C_a=c_"ice" rho_s d_a, $
$ m=clip(C_a T^* / L_f,-rho_w z_w,M_s), quad T^+=T^*-m L_f/C_a. $
$z_s,z_w$ 为雪深、积水深（m），$M_s$ 为地面雪质量（kg/m²），$rho_s,rho_w$ 为雪和模型水密度（kg/m³）；$c_"ice"=2228.261$ J/(kg·K)，$C_a$ 为 J/(m²·K)，*新* $L_f=3.34 times 10^5$ J/kg，温度相对 0 ℃ 计。正 $m$ 融雪、负 $m$ 冻结；雪质量减 $m$、水深加 $m/rho_w$，以新雪质量除密度更新雪深。水雪不足时雪温不强归零；混合表面温度只按雪覆盖比例扣同一温差（深雪按全覆盖）。小时开端在雪深大于 2 cm 时把前态雪皮温度保留下来，不随其余雪态一起钳制到气温 ±2 ℃。

== `snow_phase=:conductive`：仅深雪另外改雪土边界
深雪仍设顶层和中层各厚 0.02 m，底层厚 $d_b=z_s-0.04$ m。旧式以混合面前态 $T_"mix"^-$ 算底层失热并显式更新混合面储热，却把雪表至中层通量作为土壤 `G[1]`。新式用同一向下通量 $q$ 表示底雪失热与土柱得热：
$ R_b=d_b/(2 kappa_s), quad R_1=d_1/(2 kappa_1), quad R_C=Delta t/(c_"ice" rho_s d_b), quad
  q_"旧"=(T_b^- - T_"mix"^-)/(R_b+0.02/kappa_1), $
$ q=(T_b^- - T_1^- + q_"in" R_C)/(R_b+R_1+R_C), quad
  T_b^+=T_b^-+(q_"in"-q) R_C, quad T_"int"=T_1^-+q R_1. $
上标 −／+ 为步前／步后；$T_1^-$ 为第一土层中心温度，$d_1$ 为该层厚度（m），$kappa_s,kappa_1$ 为热导率（W m⁻¹ K⁻¹），$R$ 为 m² K/W，$q_"in"$ 为中层传入底雪的热通量，$q$ 为雪土通量（W/m²），$Delta t$ 为子步（默认 360 s）。隐式底边界防止薄底雪因显式输出过大而过冲；最终由 `UpdateHeatFlux` 计算土壤热储存。

#note[边界与源码：`snow_phase=false` 为默认兼容路径；≤2 cm 时两种新设置均沿用原浅雪度日式（气温正且有雪时，融雪量至多为可用雪，候选量为 `Tair * 0.0075 * kstep / 3600 * 0.3` kg/m²）。2–5 cm 只改相变；恰好 5 cm 不进新导热分支。其它符号报错。见 `src/snowpack.jl` · `snowpack_stage3_jl`、`snow_phase_change!`；`src/surface_temperature.jl` · `surface_temperature_jl!`；`src/inter_prg.jl`、`src/SoilPhysics/UpdateHeatFlux.jl`。]

*核验与局限。* 合成融冻用例检验雪＋积水质量不变、$m L_f=C_a(T^*-T^+)$；在 5.1／20 cm、底雪初始无上方热输入的用例，检验界面两侧通量相等与底雪温不越界。22 站主对照未开新雪相；历史水热组合同时改变求解器和土蒸，不能归因于雪，尚无独立雪深、融雪量或雪下热通量的站点验证。$R_n-H-"LE"-G$ 未扣储热及相变，不是能量闭合证据。

#pagebreak()
#cap[根汇　/　求解器负责传输，取水规则负责分配需求]
= 4　湿层如何补偿干层取水？ <roots>

== Bonan 是已有求解器，不是本次取水改动
`src/SoilPhysics/SolveSM_Bonan.jl` 在 `ccf6f08` 中已存在。`SolveSM_fn=BEPS.SolveSM_Bonan` 使用 Bonan-Q0 隐式步进，入口入渗 `inf`（cm/h）以 `Q0=-inf` 传入，下边界自由排水；`ETi` 从 m/s 换成 cm/h 作为土壤汇。默认 `SolveSM_BEPS` 用自适应显式步进；切换求解器并不替换根汇或冠层胁迫。方程及 14 站跨年结果见 `Report_China_FluxALL.typ` §7.1–7.5。

根汇旧式依赖 §2 的原生有效权重 $w_i$；五农田中原生水势响应到 3,300 cm 才开始下降（约余 26%–34% 可利用水），到 15,000 cm 时，未乘土温项的水分因子仍为 0.376，而相对导水率已约 $10^(-9)$ 至 $10^(-6)$。分给干层的需求可能超过其当步供水。新取水规则从同一 Campbell 曲线求各层含水量阈值，再按可利用比例重分配：
$ theta_i(s)=theta_("sat",i) min(abs(psi_("sat",i))/s,1)^(1/b_i), quad
  (theta_("wp",i),theta_("fc",i))=(theta_i(15000),theta_i(330)), $
$ a_i=clip((theta_i-theta_("wp",i))/(theta_("fc",i)-theta_("wp",i)),0,1), quad
  p_i^"旧"=w_i/sum_k w_k, quad p_i^"新"=w_i a_i/sum_k w_k a_k. $
$s$、$psi_"sat"$ 为吸力与饱和压力水头（cm 水柱），$b_i$ 为 Campbell 指数，$theta$ 为 m³/m³；$a_i,w_i,p_i$ 无量纲。旧式在有活性根时如上；新式若分母为零直接返回当时的 `w_norm`，原生干冷回退可能沿用旧权重。两层若 $w_i$ 等大、$a_i=(0,0.5)$，则份额从各半变为全由第二层承担；若全零则不保证停抽。设 $T$ 为上下层总蒸腾、$E_s$ 为土蒸（kg m⁻² s⁻¹），$1_(i=1)$ 仅在首层取 1，每层汇为
$ u_i=(T p_i + E_s 1_(i=1))/rho_w, quad rho_w=1025 " kg/m³" . $
若权重归一，总汇保持 $(T+E_s)/rho_w$（m/s）。不改当步冠层胁迫、总蒸腾和土蒸；后续子步可经含水量、水势反馈。不加水，也不限制单层需求或总取水量。

#callout[
*开启*：`simulate(...; root_availability=BEPS.root_availability(ps))`，可单独选择 `SolveSM_fn`。默认 `root_availability=nothing`。构造时要求各层 $0<theta_"wp"<theta_"fc"<=theta_"sat"$，不合法即报错。五农田 `uptake` 与之为同类机制；`coupled` 还用 $p_i^"新"$ 加权 $f_i$ 同步改变当步冠层胁迫（下限 0.1），只在诊断脚本中，*不是* `simulate` 的正式选项，也不是 `couple_leaf_area`。
]

#note[源码：`src/SoilPhysics/Modules.jl` · `root_availability`、`root_uptake_weights!`、`Root_Water_Uptake`；`src/inter_prg.jl` 在调用 `UpdateSoilMoisture` 前构造根汇。本机 `diagnostics/bonan_network/trial.jl` 使用独立实现。接入后 `Modules.jl` 指纹已变，正式入口复跑 B 与 `uptake` 共 46,842 个逐日 H、ET、GPP 值，逐项相等。见 `diagnostics/bonan_uptake_check/run.log`。]

*验收边界。* 土柱日残差 $epsilon=Delta S-I+D+U$（mm/d），依次为储水变化、入渗、向下底排水、求解器土壤汇。22 站单换 Bonan 后，日水残差 MAE 中位数 0.82691 → 0.00047 mm/d，但海南儋州与句容仍为 0.335、0.148 mm/d。它不含地表径流、雪或截留，亦非独立蒸腾验证；日内正负抵消，不能以日 MAE 代表子步误差。

#pagebreak()
#cap[五农田　/　同站相对原 Bonan 的碳水收益与热误差]
= 5　哪些农田站真正获益？

B 为 `canopy` 冠层上仅用已有 Bonan 的对照。五站共 7,807 个预热后站日，沿用同初值、查表参数、CMFD、GLASS LAI 和 ChinaFlux Original，不补水、不同化。H／ET 有 5 站，GPP 仅 4 站（临泽无评分）。`iteration` 只把叶温 `maxn/atol` 从 10／0.02 ℃ 改为 50／0.002 ℃；`combined` 叠加 `coupled` 和 `iteration`，旧限幅保留，未诊断迭代终止原因。

#table(columns: (1.02fr, 1fr, 1fr, 1fr, 1fr), align: (left, center, center, center, center),
  [站点], [`uptake`], [`coupled`], [`iteration`], [`combined`],
  [临泽（玉米）], [−0.2890 / +0.0325 \ —], [+0.4724 / +0.0168 \ —], [+2.3308 / +0.0222 \ —], [+2.5169 / +0.0451 \ —],
  [固城（麦–玉米）], [−0.0657 / +0.0106 \ +0.0032], [−0.2753 / +0.0478 \ +0.0125], [−0.0489 / −0.0021 \ −0.0074], [−0.5266 / +0.0497 \ +0.0083],
  [栾城（麦–玉米）], [+0.0862 / +0.0129 \ +0.0021], [+0.1585 / +0.0584 \ +0.0243], [−0.4168 / +0.0021 \ −0.0280], [−0.3297 / +0.0507 \ +0.0018],
  [句容（水稻）], [−0.0088 / +0.0007 \ +0.0003], [−0.0126 / +0.0009 \ +0.0004], [+0.2781 / +0.0429 \ +0.0058], [+0.2466 / +0.0442 \ +0.0067],
  [长岭（水稻）], [−0.0164 / +0.0022 \ +0.0011], [−0.0455 / +0.0045 \ +0.0031], [+0.2012 / +0.0232 \ +0.0007], [+0.1347 / +0.0286 \ +0.0056],
)
#note[表　候选减 B；每格第一行为 ΔH RMSE（W/m²）／ΔET NSE，第二行为 ΔGPP NSE。据 `bonan_network/REPORT.md` §2。]

*碳水挽回不等于全面超过原冠层。* 从 `canopy` 换 B 时五站 ET NSE 均降，四站 GPP NSE 均降。相对 B，`uptake` 与 `coupled` 均使 ET 5/5、GPP 4/4 站 NSE 提高，且 H RMSE 不升并兼有双 NSE 增益的均为 3/4；双 NSE 各至少 +0.001 后只剩固城、长岭。临泽、栾城 `coupled` 的 H RMSE 回升；句容双 NSE 增益不足 0.001。对 `canopy`，`coupled` 没有站的 ET 或 GPP NSE 提高。

== 根汇、水账与独立探头
- *低于 Campbell 凋萎点的正根汇需求*（非实测取水）在栾城由 B 的 194.63 mm 降至 `uptake`／`coupled` 的 0；临泽则 142.80 → 24.94／94.16 mm，`coupled` 回退率 35.68%。相对 B，临泽 `coupled` 多耗库 28.37 mm、只多入渗 0.33 mm；栾城主要少排水（173.98 mm）。需求重分配不等于额外供水。
- *仍未闭账。* 根汇与土蒸的汇项换算只差舍入，但句容 B → `coupled` 累计净残差 −270.60 → −270.70 mm，日 MAE 仍约 0.148 mm/d，不能从饱和同现判为溢流。临泽 `combined` 的新增净数值正项约 +8.48 mm，不是真实水源。
- *独立 SM 对照只覆盖两探头。* 临泽 10 cm（第 2 层，632 日）和栾城 20 cm（第 3 层，1,041 日）均未输入此试验；B → `uptake` → `coupled` 的 RMSE 分别为 0.1973 → 0.1746 → 0.1852、0.0940 → 0.0841 → 0.0869 m³/m³，NSE 均仍为负。它们在 §6–7 的另一试验是输入，不再独立。

*删年仅是敏感性检验。* 从既有配对轨迹剔除一个公历年（含部分年），对剩余同日重新评分；不足 90 日或零观测方差不评，不重新模拟，也不是外样本。`coupled` 在固城各次 H/ET/GPP NSE 均升；栾城 ET/GPP 始终升、H 始终降；临泽去掉 2013 年后 ET ΔNSE 变为 −0.0256，句容去掉 2016 年后为 −0.00051，长岭 H、GPP 各有一次近零翻转。临泽 `uptake` 的 H、ET NSE 各次均升，但不支持按站拼接方案。

#pagebreak()
#cap[SM 同化　/　观测只能在可用之后修正状态]
= 6　如何用日均含水量订正漏记的增湿？ <assim>

== 与旧 `SM_obs` 强制模式不同
`simulate(...; SM_obs=...)` 每小时直接写入观测含水量并绕过土壤水求解，不适合仅在少数可信增湿事件补水。新文件 `src/sm_assimilation.jl` 不由 `using BEPS` 自动载入；在包根目录显式引入，土柱仍继续预报。示例中的 `daily_sm` 是层×日矩阵，`obs_dates`、`sm_dates` 采用同一观测时区，`dates` 是模型的逐小时时钟：

```julia
using BEPS
include("src/sm_assimilation.jl")
aligned = align_daily_sm_obs(daily_sm, obs_dates, sm_dates)
flux, et, states, caches, added_mm = simulate_sm_assim(
    forcing, lai, dates; ps, state, SM_obs=aligned, sm_dates,
    SolveSM_fn=BEPS.SolveSM_Bonan)
```

`align_daily_sm_obs` 将日均值放到*次日 00:00*，不能用该日信息提前更新；无对应时刻、缺测或越界的值跳过，其余位置为 `NaN`。要求观测日标签及目标时刻不重复。封装要求矩阵为 `state.n_layer × forcing.ntime`，两个时钟均为连续整点 `DateTime`；时区转换由调用者完成。示例显式换 Bonan，封装默认仍用 `BEPS.SolveSM_BEPS`；`SM_obs=nothing` 时退回原模拟并返回全零增量。不要将日均矩阵另传给旧入口。

== 何时允许更新？一次最多加多少？
1. 在观测时钟 00:00、且有至少 48 小时历史时，只在该小时首个子步、*入渗已定且土水求解前*检查。同化日与前一日两列均须为有限的 0–1 值；降水窗口为之前 48 小时加当前小时，累计不超过 1 mm，非有限、负值或有雨但气温不大于 0 ℃ 均拒绝。
2. 同一窗口内若模型报告积雪、积水（大于 $10^(-9)$ m）或超过穿透雨的入渗（融雪迹象而非实测），不更新；目标层还须土温大于 0 ℃ 且无冰。间隔缺测不跨日补齐。阈值可调但须合法；本试验另用全 `NaN` 禁用预热期，并非封装自动预热。
3. 设相邻两日观测增量 $delta=y_d-y_(d-1)$，层含水量单位 m³/m³。默认 $0.02<=delta<=0.20$；目标 $y^*=min(y_d,theta_"sat")$ 比步前状态 $theta^-$ 至少高 0.01 才补，且不得补到低于 $theta_"res"$ 的位置：

$ theta^+=min(y^*,theta^-+delta), quad
  A=1000 sum_i (theta_i^+-theta_i^-) d_i. $

$A$ 为每小时实际加入的等效水深（mm），$d_i$ 为层厚（m）。达不到下界就跳过，不追补累计偏差、不跨层摊派。同时更新 `θ`、`θ_prev` 后调用原求解器；已确定的本步入渗和根汇不据此重算。`kstep` 默认 360 s；使用与主循环一致、整分一小时的子步。

#note[源码：`src/sm_assimilation.jl` · `align_daily_sm_obs`、`simulate_sm_assim`、`_sm_assim_little_rain`、`_sm_assim_correct!`；`src/SoilPhysics/UpdateSoilMoisture.jl` · `UpdateSoilMoisture` 回调位置。天气门槛排不净格点漏雨、传感器异常或泥土局地供水；该增量计作土壤状态源，不是雨量、灌溉或额外的地表入渗。]

#pagebreak()
#cap[同化两站　/　效果、反例与剩余验收项]
= 7　同化改善了哪些指标？

两站用原 Bonan 作对照，均采用相同的 `canopy` 冠层配置（守恒短波、冠层温湿度节点和下层完整叶温响应诊断）、CMFD V2.0、GLASS LAI、相同初态与查表参数；无根汇候选的额外调整。北京时间日均 SM 只用于同化，模型太阳时钟仍按原 UTC 输入；前 365 天不更新、不评分。临泽 10 cm 对应第 2 层 5–15 cm，栾城 20 cm 对应第 3 层 15–35 cm；分别有 632、1,041 个有效输入日。输入窗口从第一条到最后一条观测可用于订正的模型日（含缺测）：临泽 2013-04-19 至 2015-04-14，栾城 2014-03-30 至 2017-10-01，并非只选更新日。

#table(columns: (1.52fr, 1.02fr, 1.13fr, 1.02fr, 1.02fr), align: (left, center, right, right, right),
  [站点与窗口], [有效日 \ H / ET / GPP], [H RMSE \ W/m²], [ET NSE], [GPP NSE],
  [临泽　全期], [987/692/—], [22.17 → 21.61], [−.061 → .024], [—],
  [临泽　输入窗口], [687/574/—], [20.27 → 19.49], [.105 → .220], [—],
  [栾城　全期], [3653/3653/3613], [19.01 → 19.07], [.476 → .501], [.655 → .667],
  [栾城　输入窗口], [1282/1282/1261], [20.45 → 20.63], [.448 → .519], [.645 → .679],
)
#note[表　无同化 → 有同化。临泽实际更新 9 日（72.12 mm），栾城 11 日（105.50 mm）。栾城全期 H 的 $r$ 和去偏误差略改善，但负偏差加深、振幅减弱；两站各窗口 H NSE 仍为负。临泽 GPP 不补值。]

== 实际加入的水必须单列
以 mm 累加，残差 $epsilon=Delta S-A-I+D+U$，$A$ 只计实际状态跃变，$I$ 只计原生入渗。临泽全期累计残差 +10.90 → +4.77 mm，日残差 MAE 0.01022 → 0.00967 mm/d；输入窗口日 MAE 反而由 0.00398 升至 0.00594 mm/d。栾城全期累计残差 −8.02 → −6.76 mm，日 MAE 0.00264 → 0.00229 mm/d。

临泽 2013-08-14 实际补 15.733 mm，首个 360 s 子步残差 −2.515 mm；旧无上限探针同日直接补 30.511 mm，首步残差 −22.896 mm。限量减小了突湿扰动，*没有改变求解方程或保证守恒*。当时刻门槛等表观条件满足，仍可因既往模型湿历史或限量后的含水量未达下界而不更新；独立回放核对全部 20 次更新，与正式结果的时刻与增量一致。

== 回归与验收边界
*已核验*：同化诊断的全 `NaN` 输入与原入口的逐小时通量、状态及日水账相同；同化轨迹在首个实际更新前与对照相同。实际同化向量与储水跃变最大差 $7.28 times 10^(-14)$ mm。`SM_Assimilation/` 下的 `test-root-uptake.jl`（65 项）和 `test-sm-assimilation.jl`（55 项）覆盖根汇、限量订正、时序及回退。本地合成测试 `test/modules/test-spac-coupling.jl` 共 126 项通过，覆盖面积、蒸发、线性胁迫和雪的局部检验。五农田 25 次逆序复跑核对 39,035 个评价站日，665,850 项比较无超差。复算一致不等于模型水量守恒。

*尚待验证*：独立的 SAI、叶温、蒸腾与土蒸分量；雪深、融雪及土壤热过程；湿润后首子步的 Bonan 失水、临泽根汇回退、句容负残差的来源；有实测降水与地块供水记录的独立事件检验。点探头映射到模型层存在代表性误差，两站 SM 已用于订正，不能再宣称独立精度；清洗后零降水不能代表原始强迫无缺测。各过程保留独立开关，不据这些诊断切换默认。
