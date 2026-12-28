#set document(title: "BEPS 感热与冠层能量交换：源码变更验收稿")
#let ink = rgb("182c3c")
#let teal = rgb("006b69")
#let muted = rgb("455e6d")
#let rule = rgb("bdcdd2")
#let paper = rgb("f1f6f7")
#let warn = rgb("98401d")
#let sans = ("Arial", "PingFang SC")
#set text(font: ("Times New Roman", "Songti SC"), size: 11.5pt, lang: "zh", fill: ink)
#set par(justify: true, leading: 0.85em, spacing: 0.95em)
#set page(paper: "a4", margin: (x: 20mm, top: 22mm, bottom: 21mm),
  header: [
    #set text(font: sans, size: 8.5pt, fill: muted)
    *BEPS.jl*　/　物理过程验收 #h(1fr) 感热与冠层能量交换　·　2026-12-28
    #v(3pt)
    #line(length: 100%, stroke: 0.45pt + rule)
  ],
  footer: [
    #line(length: 100%, stroke: 0.45pt + rule)
    #v(3pt)
    #set text(font: sans, size: 8.5pt, fill: muted)
    源码基准　c75db72　/　工作区差异　7befe4df4c67 #h(1fr) #context [#counter(page).display()　/　#counter(page).final().first()]
  ],
)
#show heading.where(level: 1): it => block(above: 0pt, below: 12pt)[#text(font: sans, size: 18pt, weight: "bold", fill: ink, it.body)]
#show heading.where(level: 2): it => block(above: 13pt, below: 7pt)[#text(font: sans, size: 12pt, weight: "bold", fill: teal, it.body)]
#show raw: set text(font: ("Menlo", "DejaVu Sans Mono", "PingFang SC"), size: 0.92em)
#show raw.where(block: true): it => block(width: 100%, inset: (x: 9pt, y: 6pt), fill: paper, radius: 2pt)[
  #set par(leading: 0.6em, justify: false)
  #it
]
#show math.equation.where(block: true): set block(above: 0.62em, below: 0.62em)
#set table(stroke: (x: none, top: none, bottom: 0.45pt + rule), inset: (x: 4pt, y: 5.7pt),
  fill: (_, y) => if y == 0 { paper })
#show table: set text(size: 10pt)
#show table: set par(leading: 0.5em, justify: false)
#let note(body) = block(above: 6pt, below: 6pt)[#set par(leading: 0.6em)
  #text(size: 9.3pt, fill: muted, body)]
#let decision(body, color: teal) = block(width: 100%, stroke: (left: 2.2pt + color),
  fill: color.lighten(95%), inset: (x: 10pt, y: 7pt))[#body]

= 01　感热与冠层能量交换：源码变更验收稿

#decision(color: warn)[*建议分项验收，暂不切换默认方案。* 回归测试全部通过，但默认数值已改变。在单独启用冠层空气节点与守恒短波的算例中，按默认迭代设置计算，叶面汇入与冠层向大气输出的感热相差 44.78 W m⁻²。此差值来自受控算例，不是通量站平均误差。]

== 验收范围

本稿核对 `git diff HEAD -- src/`，基准为 `c75db72`，共 13 个文件，新增 413 行、删除 137 行。行号指本次工作区快照，路径均相对 `src/`。测试和站点结果只作为证据；不把先前 PR、土壤求解器对照或观测订正计入本次源码改动。

#table(
  columns: (2.3fr, 0.84fr, 3fr, 0.64fr), align: (left, center, left, center),
  [*文件*], [*增 / 删*], [*核查对象*], [*节*],
  [`beps_modern.jl`], [41 / 4], [输入校验、关键字透传与聚集指数], [02],
  [`DataType/Params/Param_Init.jl`], [1 / 0], [从植被表读取 Ω], [02],
  [`DataType/Params/Params.jl`], [4 / 0], [三个可率定的阻力参数], [03],
  [`SPAC/SPAC.jl`], [10 / 5], [湿空气密度、比湿与干湿表常数], [03],
  [`DataType/AeroConsts.jl`], [44 / 36], [热粗糙度、稳定度和阻力], [03],
  [`evaporation_canopy.jl`], [2 / 2], [截留蒸发与升华的气压传递], [03],
  [`evaporation_soil.jl`], [3 / 2], [地表蒸发的气压传递], [03],
  [`netRadiation.jl`], [45 / 5], [短波截获和层内散射再分配], [04],
  [`heat_H_and_LE.jl`], [51 / 13], [叶温、蒸腾、感热限幅和共享热节点], [05–06],
  [`surface_temperature.jl`], [18 / 5], [无雪地表温度与向下导热], [05],
  [`inter_prg.jl`], [182 / 58], [子步、叶温迭代、冠层节点及通量输出], [04–07],
  [`photosynthesis.jl`], [5 / 2], [总同化与净同化区分], [07],
  [`photosynthesis_helper.jl`], [7 / 5], [四类叶片传参及 C 后端限制], [07],
)

== 调用与反馈

`simulate` 逐时调用 `inter_prg_jl`；每个子步由 `solve_canopy_energy_balance!` 联立更新阻力、辐射、气孔导度和叶温，随后计算地表能量与土壤水热。`update_ET!` 最后合并热量和水量。图表中的 H 对应输出 `SH`，LE 对应 `LH`，G 向下为正，H 和 LE 向上为正。

== 如何判断本次修改是否有效

+ *代码回归*：同一输入分别运行 HEAD 和快照，确认不开实验开关时哪些结果已变（第 02 节）。
+ *物理约束*：分开检查短波预算、叶片和地表能量方程、节点两侧通量，不能用总 H 的加和恒等式代替节点守恒（第 03–07 节）。
+ *观测检验*：同一份新代码内切换方案，按站汇总 H、ET 与 GPP。站点基线不是 HEAD；第 08 节只评估选项组合，第 09–10 节给出复核方法与验收清单。

#pagebreak()
= 02　默认行为与接口兼容性

*旧调用无需增加参数，但不能据此认定数值向后兼容。* 即使不打开实验开关，聚集指数来源、空气热力性质、空气动力阻力、H 下限和迭代退出逻辑也已改变。

== 输入到主循环的路径

`simulate`（`beps_modern.jl:53–116`）逐小时取气压，将 Ω 和气压交给 `inter_prg_jl`。后者在每个子步求解冠层、地表与土壤状态。原 `simulate` 从 `ps.veg.Ω` 取值，额外关键字未传入主循环。现在显式 `clumping` 优先，否则取参数值，并透传其余关键字。下列代码摘自行号 91、110；文中片段省略不相关行，第 09 节为完整算例。

```julia
Ω = FT(isnothing(clumping) ? ps.veg.Ω : clumping)
pressure_i = FT(pressure isa Real ? pressure : pressure[i])
```
#table(
  columns: (1.2fr, 1.3fr, 3fr),
  [*入口*], [*默认值*], [*规则及影响*],
  [`pressure`], [101.325 kPa], [标量或等长逐时向量；范围 20–120 kPa。CMFD 的 Pa 先除以 1000。],
  [`clumping`], [`nothing`], [要求 $0 < Omega <= 1$。`Param_Init.jl:24` 读 `clumping_index`，CRO 为 0.80、ENF 为 0.62。直接构造 `ParamVeg` 的字段默认仍为 0.85。],
  [`SolveSM_fn`], [`SolveSM_BEPS`], [本差异未切换土壤水求解器。不得把 Bonan 的收益归入本轮测试。],
)

== 同输入核验一：现代入口，单小时

用 `test/modules/test-energy-budget.jl:77–85` 的 CRO / loam 算例：2020-06-21 04:00，120°E、35°N，LAI = 2，短波 600、长波 350 W m⁻²，气温 20 °C，RH 50%，风速 3 m s⁻¹，无雨。两份代码各自以 `InitState0` 初始化，均取末子步通量。

#table(columns: (2.2fr, 0.8fr, 1fr, 1fr, 1fr, 1.1fr), align: (left, right, right, right, right, right),
  [*版本与选项*], [*Ω*], [*H*], [*LE*], [*Rn*], [*GPP*],
  [HEAD 默认], [0.85], [124.50], [241.56], [453.39], [1.1759],
  [工作区默认], [0.80], [132.03], [227.12], [448.03], [1.1550],
  [工作区显式 Ω = 0.85], [0.85], [133.34], [228.21], [448.42], [1.1749],
)
#note[H、LE 和 Rn 单位为 W m⁻²，GPP 为 g C m⁻² h⁻¹。固定 Ω 后仍有差异，说明不能把默认输出变化全部归因于植被查表。该算例只检验可重复性，不判断观测精度。]

```julia
f, _, _, _ = simulate(met, [2.0], [DateTime(2020, 6, 21, 4)];
    ps, state, lon=120.0, lat=35.0)  # 对照组另加 clumping=0.85
```

== 同输入核验二：旧入口，全年

按 `test/test-beps_main.jl:1–25` 用 2010 年示例驱动、`clumping=0.85` 和 Julia 后端分别运行。年蒸发量 `sum(f.Evap)` 从 62.5375 变为 89.6168 mm，年蒸腾量从 202.8531 变为 213.5461 mm；年平均 H 从 −96.28 变为 −119.42 W m⁻²。

#decision(color: warn)[*待签认：* `Evap` 的回归期望已从 62.5378 改为 89.6167 mm，容差仍为 1 mm。新值可复现，但修改期望值不等于证明蒸发增加约 43.3% 合理。应按阻力、热力参数和迭代退出策略分解差异。]

#pagebreak()
= 03　气压、热粗糙度与稳定度

== 统一湿空气热力性质

原气象包用固定密度 1.292 kg m⁻³，稳定度系数另用 1.225 kg m⁻³ 和固定比热。高海拔站点即使温湿度相同，单位体积空气的热容量也不同。现在 `SPAC/SPAC.jl:45–61` 以气压 $p$、水汽压 $e$（均为 kPa）和绝对温度 $T_K=T_a+273.15$ 计算：

$ rho = 1000/T_K (max(p-e,0)/287.05 + e/461.5), quad q = (0.622 e)/(p-0.378 e), $
$ c_p = 1004.65(1+0.84q), quad gamma = 0.066 p / 101.325 . $

$rho$ 为 kg m⁻³，$c_p$ 为 J kg⁻¹ K⁻¹，$gamma$ 为 kPa K⁻¹。比湿和比热沿用 `SPAC/helper.jl:32–34,55–57`。气压也传入 `evaporation_canopy.jl:4–10`、`evaporation_soil.jl:14–17`、`heat_H_and_LE.jl:14–17,65–69` 及地表温度模块。土壤蒸发仍以地表温度打包气象量，并非所有过程都取同一温度。

== 把长度倒数换成无量纲稳定度

`DataType/AeroConsts.jl:61–103,121–173`。旧变量名 L 实为 $1/L$，对有量纲的量限幅；热阻沿用动量粗糙度，最后截到 2–100 s m⁻¹。新路径保留中性风速关系，分别处理热量和动量粗糙度。设冠高 $h$，$d=0.8h$，$z_(0m)=0.08h$，$z=z_"eff"-d$，$k=0.4$。

$ z_(0h) = z_(0m) exp(-B), quad u_* = (k U)/(ln(z/z_(0m))), quad L^(-1) = -(k g H_"it")/(rho c_p T_K u_*^3) . $

$H_"it"$ 是迭代反馈的感热，不是小时总 H。`inter_prg.jl:134,438–439` 每个子步用上一子步上层 H 初始化；节点模式在子步内改用节点至参考高度的通量，非节点模式仍用上层 H。令 $zeta(x) = "clamp"(x/L,-2,1)$，热量稳定度积分及上层阻力为

$ Psi_h(s) = cases(-5s & s >= 0, 2 ln((1+sqrt(1-16s))/2) & s < 0), quad
  r_(a,o) = (ln(z/z_(0h)) - Psi_h(zeta(z)) + Psi_h(zeta(z_(0h))))/(k u_*) . $

```julia
inv_L::FT = coef_L * SH_o_p
ζ::FT = clamp(zh * inv_L, FT(-2.0), FT(1.0))
ζ0::FT = clamp(z0h * inv_L, FT(-2.0), FT(1.0))
```

修正阻力非正或非有限时采用中性值；无有效摩擦速度时，三项阻力返回 200、200、600 s m⁻¹。冠内扩散系数为 $K_h=0.41 u_* (h-d)/phi_h$；稳定时 $phi_h=1+5 zeta$，否则为 $(1-16 zeta)^(-1/2)$。

#table(columns: (1.35fr, 1.45fr, 3.6fr),
  [*`ps.veg` 参数*], [*默认 / 率定范围*], [*实现含义（`DataType/Params/Params.jl:37–39`）*],
  [`kB_inv`], [ln 10 / 1–5], [$B=ln(z_(0m)/z_(0h))$，默认热粗糙度为动量的 1/10。],
  [`rb_scale`], [1 / 0.5–2], [先将叶边界层阻力限制在 40 s m⁻¹ 以内，再乘该系数。],
  [`ra_g_min`], [120 / 50–300], [地表至大气总阻力下限，单位 s m⁻¹。],
)
#note[注意：`safe_wind_ref` 只调整计算高度，并未把输入风速外推至新高度。对高冠层站，应另核风速参考高度。上表是参数边界，不等于运行时自动截断。]

#pagebreak()
= 04　短波截获与再分配

*修改原因。* 原分支的三层净直射相加已为 $(1-alpha_o)B_0$，散射项又从入射直射 $B_0$ 增加两项，未同步扣除能量。透射用叶面积 LAI，回算冠层吸收却还包含枝干。新分支用植物面积 PAI 统一收支；旧分支仍是默认路径。

== 第一步：控制入射量与低太阳高度角

`netRadiation.jl:55–79,143–159`，`inter_prg.jl:297–303`。令 $mu=cos theta_z$，$S$ 为入射短波，$B_0$ 为原直散分解给出的直射量。白天截断阳面束强度时，超出部分转入散射，而不是丢弃：

$ B=min(B_0, 2 mu dot 0.7 dot 1362), quad D=S-B, quad b=B/(2 mu) . $

```julia
ra.Rs_dir = min(ra.Rs_dir, 2 * max(cosz, 0) * (0.7 * 1362))
ra.Rs_df = cosz > 0 ? Rs - ra.Rs_dir : 0.0
beam = cosz > 0 ? 0.5 * ra.Rs_dir / cosz : 0.0
```

当 $mu<=0$ 时，此分支将直、散射都置零。$P_j$、$P_j^+$ 分别是第 $j$ 层总 PAI 和阳面 PAI，后者已包含上层遮蔽（`SPAC/lai2.jl:6–10`），不能再乘一次直射透射率。

== 第二步：先截获，再吸收

对上下层 $j in {o,u}$，散射透射率 $tau_j=exp[-0.5 Omega P_j/(0.537+0.025 "LAI"_j)]$。下表先列到达并被该层截获的能量，再分别乘 $1-alpha_j$ 得到净吸收量 $B_j,D_j$。单位均为 W m⁻² 地面面积。

#table(columns: (1fr, 2.2fr, 2fr, 1.3fr), align: (left, center, center, center),
  [*位置*], [*直射截获*], [*散射截获*], [*吸收比例*],
  [上层], [$b P_o^+$], [$D(1-tau_o)$], [$1-alpha_o$],
  [下层], [$b P_u^+$], [$D tau_o (1-tau_u)$], [$1-alpha_u$],
  [地表], [$max(0,B-b(P_o^+ + P_u^+))$], [$D tau_o tau_u$], [$1-alpha_g$],
)

== 第三步：只在层内转移散射

`conserve_shortwave=true` 启用上表；`scatter_shortwave=true` 隐含该方案。两者默认均为 `false`。仅在开启散射时，令 $f_j=c_j exp(-mu)P_j max(0,1.1-0.1 P_j)$，其中 $c_o=0.07$、$c_u=0.05$；否则 $f_j=0$。`netRadiation.jl:160–172` 的操作等价于

$ B'_j=(1-f_j)B_j, quad D'_j=D_j+f_j B_j, quad B'_j+D'_j=B_j+D_j . $

```julia
ra.Rns_o_df += fo * ra.Rns_o_dir
ra.Rns_o_dir *= 1 - fo
```

#decision[*验收判据：* 每层阴面吸收为 $D'_j/P_j$（零面积则取零），阳面再加 $b(1-alpha_j)(1-f_j)$。按两类 PAI 积分应等于层吸收总量；开关散射不改变此总量。此为单次截获近似，不代表多次散射模型，也不保证长波及湍流收支闭合。]

#pagebreak()
= 05　叶温、感热与无雪地表

== 叶片能量方程：限制绝对温差还是迭代步长

`heat_H_and_LE.jl:81–127`、`inter_prg.jl:375–405,442–464`。令 $T_r$ 为叶片交换所用空气温度，默认是参考气温，启用节点时为冠层空气温度。$D=max(e_s(T_r)-e_r,0)$，$Delta$ 是饱和水汽压曲线斜率，$X$ 为湿润与积雪比例之和。将潜热对温差作一阶展开：

$ p^*=(g_w+X g_"wet")/gamma, quad H_l=rho c_p g_h (T_l-T_r), quad
  "LE"_l=rho c_p p^* [D+Delta(T_l-T_r)] . $
$ T_l^* = T_r + (R_(n,l)-rho c_p p^* D)/(rho c_p (g_h+Delta p^*)) . $

旧路径用固定密度并限制叶温；本次传入气象包密度。默认 `legacy_temperature_bounds=true` 仍把 $T_l^*$ 限制在 $[T_r-3,T_r+5]$ °C；关闭后改用阻尼，不再固定叶片与空气的最终温差。非有限候选回退到上一次叶温。

```julia
isfinite(Tc_raw) || return Tc_old
Tc_old + relaxation * clamp(Tc_raw - Tc_old, -max_step, max_step)
```

默认 `relaxation=0.5`、`max_temperature_step=5.0`，先限幅再阻尼，单次最多改变 2.5 °C。四类叶温变化均小于 `atol=0.02` °C 才满足叶温条件。原判断为 `n_iter > maxn`，现为 `>=`；到上限时将 `Tc_new` 回退到 `Tc_old`，节点亦回退，不再仅修改旧温度。回退不等于物理收敛。

== 去掉层感热的人为下限

`heat_H_and_LE.jl:65–78` 原来分别执行 `max(-200.0, SH_o)` 与 `max(-200.0, SH_u)`。现直接按 PAI 积分，保留强下行感热。`DataType/OUTPUT.jl:66` 仍按 $H=H_o+H_u+H_g$ 输出。叶温受限时，即便此式成立，叶片仍可能存在能量残差。

== 无雪地表：表皮与首层中心配对

`surface_temperature.jl:39–46,139–173`。旧路径使用第二层温度、整层与半层距离不一致，并将 G 截至 ±100 W m⁻²。仅当 `ground_skin=true` 且雪深恰为零，改用无热容表皮，令 $k_h=rho c_p g_(h,g)$、$k_s=2 kappa_1/(Delta z_1)$，$T_1$ 为 `state.Tsoil_c[1]`：

$ T_s = T_a + (R_(n,g)-"LE"_g+k_s(T_1-T_a))/(k_h+k_s), quad G=k_s(T_s-T_1) . $

```julia
Ts = T_air + (radiation_g - LE + ks * (T1 - T_air)) / (kh + ks)
Tsnow_c .= Ts
return ks * (Ts - T1)
```

向下 G 为正，$R_(n,g)-"LE"_g=H_g+G$。热储由首层处理，表皮不改写 $T_1$。有雪时仍走原路径。另一个开关 `couple_ground_longwave` 仅把地表长波所用温度从气温换成上一子步的地表温度（`inter_prg.jl:139`），不是同步迭代。两项默认均关闭。

#pagebreak()
= 06　冠层空气节点：方程与守恒检验

== 为什么引入公共空气节点

原路径给每类叶片分别串联到大气的阻力。面积增加时，并联后的冠层交换能力也随之增加。新实现提供两种互斥试验，默认均不启用（`inter_prg.jl:33–39,335–364`）。

+ *阻力分摊*：`canopy_aerodynamic_resistance_share` 取 $s in [0,1]$，默认 0。热量和湿表面用 $G_a/max(P,1)^s$；蒸腾和 CO₂ 通路用 $G_a/max("LAI",1)^s$。上下层的原始 $G_a$ 分别为 $1/r_(a,o)$、$1/(r_(a,o)+r_(a,u))$。
+ *显式节点*：`canopy_air_node=true` 时，叶片支路的空气动力导度置为 `Inf`，即去掉该段串联阻力。叶片通过边界层与同一个空气节点交换，节点经 $G_a=1/r_(a,o)$ 连至参考高度。地面仍直接连参考大气，不经过该节点。

== 节点温度与水汽压

叶类 $i$ 包括上、下层的阳面和阴面。令 $a_i=P_i g_(h,i)$，$w_i="LAI"_i g_(w,i)+P_i X_i g_("wet",i)$。在节点不储热、不储水的假设下，`inter_prg.jl:407–432` 的候选解为

$ T_c^* = (G_a T_a + sum_i a_i T_i)/(G_a + sum_i a_i), quad
  e_c^* = (G_a e_a + sum_i w_i e_s(T_i))/(G_a + sum_i w_i) . $

每个子步从 $T_a,e_a$ 开始，按系数 $lambda$ 松弛两个状态，并把水汽压截到 $[0,e_s(T_c)]$。叶片温度保留旧边界时，节点仍使用 `relaxation`。节点额外要求温差小于 `atol`、水汽压变化小于 $10^(-4)$ kPa。

```julia
Tcan_raw = (Ga_o * Tair + ghT_sum) / (Ga_o + gh_sum)
Tcan = Tcan_prev + relaxation * (Tcan_raw - Tcan_prev)
```

== 为什么要验算节点的两侧通量

`inter_prg.jl:438–439` 用节点向参考高度的感热更新稳定度；第 145、190–194 行未采用第 5 个返回量，常规节点路径另以叶面感热之和输出冠层 H。固定本轮导度、叶温时，两侧应满足

$ delta H = underbrace(rho c_p sum_i a_i(T_i-T_c), "叶面汇入") -
  underbrace(rho c_p G_a(T_c-T_a), "节点输出") = rho c_p (G_a+sum_i a_i)(T_c^*-T_c) . $

#decision(color: warn)[*实测代码行为：* 第 09 节受控算例中，默认 `maxn=10`、`atol=0.02` 得 $delta H=44.78$ W m⁻²。提高迭代上限到 50 后仍相差 4.21 W m⁻²。仅检查温度增量或 `SH == Qhc_o + Qhc_u + Qhg`，都不能证明节点闭合。建议在默认启用前直接检验两侧热通量，并记录到限回退次数。]

== 另设诊断：让地表参与同一个热节点

`shared_heat_diagnostic=true` 必须与 `canopy_air_node=true` 联用。`heat_H_and_LE.jl:48–63` 在叶温、地温已定后重算 H，不反馈至稳定度、ET、GPP 或预报状态（`inter_prg.jl:211–221`）。令 $r=r_(a,g)-r_(a,o)>=0$，$M=G_a+sum_i a_i$，$J=sum_i a_i(T_i-T_a)$，$t_s=T_s-T_a$，则

$ delta T_c=(r J+t_s)/(1+r M), quad H_g=rho c_p (M t_s-J)/(1+r M) . $

由此 $H_o+H_u+H_g=rho c_p G_a delta T_c$，且 $r=0$ 时节点温度等于地温。这个代数恒等式只约束诊断输出，不修复上面迭代节点的残差。开关默认关闭。

#pagebreak()
= 07　光合口径与小时通量输出

== `gross_gpp`：改变输出量，不改变气孔反馈

`photosynthesis.jl:41–48,68–71,115–128`、`photosynthesis_helper.jl:7–36`。原先以截零净同化代替总同化。令 $A_n^*$ 为光合求解器尚未截零的净同化，$R_d$ 为本次光照与温度下的呼吸速率。净同化、总同化的定义为

$ A_n=max(0,A_n^*), quad A_g=cases(max(0,A_n^*+R_d) & "PPFD">0, 0 & "PPFD"=0) . $

```julia
Ag = PPFD > 0 ? max(0.0, An + Rd) : 0.0
An = max(0.0, An)
```

```julia
return gs_w, gross_gpp ? Ag : An, ci
```

先恢复总量、再截断净值，避免弱光下把已截零的净值加上全部呼吸。夜间总同化为零。`gross_gpp=false` 仍输出非负净值；启用后，四类叶片 `Ac` 及由其计算的 GPP 改为总同化。`gs_w` 和 `ci` 仍由净值求得，C 光合后端拒绝该选项。短波再分配则改变实际光照输入，不能与仅改变输出定义混为一谈。

#note[待核查的温度基准：`inter_prg.jl:324–325` 仍以外界气温预计算 `PhotoConsts!`；`:383–386` 启用节点后则传入冠层气温与水汽压。应核对两处温度选择的物理含义，避免把仅改变输出口径误认为已更新全部光合温度响应。]

== `mean_fluxes`：平均速率，保留末态

原路径把小时最后一个子步的瞬时速率外推至整小时。`inter_prg.jl:99–105,211–248` 改为可选累加。设等长子步数 $N=3600/Delta t$，默认 $Delta t=360$ s。启用时，$N$ 必须为正整数且子步覆盖整小时，否则抛出参数错误。对每项速率 $F$，

$ F_h=cases(F_N & "末子步，默认", (1/N) sum_(k=1)^N F_k & "子步平均") , quad
  "GPP"_h = 12 times 3600 times 10^(-6) sum_i overline(A_i "LAI"_i) . $

`multiply!(GPP, Ac, LAI)` 先将每类同化速率换算到地面面积。小时碳量单位为 g C m⁻²；上式横线表示所选的时间聚合。`update_ET!` 对水分速率乘 3600，H 和 LE 仍以 W m⁻² 表示。

```julia
n = mean_fluxes ? kloop : 1
mid_flux.Net_Rad = rn_sum / n
```

#table(columns: (1.4fr, 3.6fr),
  [*对象*], [*启用平均后的行为*],
  [累加并平均], [九个水分速率、三个感热分量、四个碳同化分量及净辐射。],
  [不参与平均], [土壤水热状态、积雪、叶片缓存、`state.Qhc_o`、`mid_flux.inf`。],
  [核查时序], [小时平均 Rn、H、LE 不宜直接减去末子步的 G 并宣称为小时闭合误差。应先同步积分并核算储热及相变。],
)
#note[两项选项均默认关闭。第 08 节用 `baseline_gross` 同时统一碳口径和时间聚合，避免将输出定义的变化误判为过程改进。]

#pagebreak()
= 08　ChinaFlux 观测证据与适用范围

*本节是新代码内部的对照，不是 HEAD 与工作区的对照。* 复核 `Project_ChinaFlux/OUTPUT/Hs_energy_validation/group.csv`，使用同一套历史分组参数，不重新率定，未对 H 施加新的 Bowen 比订正。首 365 天用于状态演化和分组选择，后续按北京时间逐日评价。此处 `baseline` 也使用了新阻力方案和 CMFD 气压，未开启 `shared_heat_diagnostic`。14 个 H 站、24,150 个站日，ET 14 站、GPP 12 站。与土壤水分检验的 14 站并非同一集合。

== 逐站计算，再取站间中位数

#table(columns: (1.85fr, 0.85fr, 0.93fr, 0.89fr, 0.72fr, 0.86fr, 0.86fr, 0.86fr),
  align: (left, right, right, right, right, right, right, right), inset: (x: 3pt, y: 4.3pt),
  [*配置*], [*RMSE*], [*ubRMSE*], [*Bias*], [*R²*], [*NSE*], [*ET*], [*GPP*],
  [`baseline`], [25.75], [23.58], [−9.67], [.124], [−.433], [.267], [.532],
  [`skin`], [25.17], [23.83], [−6.00], [.170], [−.515], [.271], [.532],
  [`node`], [25.17], [22.94], [+7.42], [.302], [−.425], [.429], [.420],
  [`shortwave`], [31.32], [23.37], [−20.71], [.083], [−.842], [.145], [.473],
  [`shortwave_node`], [23.18], [21.79], [−1.86], [.281], [−.283], [.331], [.427],
  [`combined`], [25.62], [22.28], [−5.56], [.229], [−.358], [.332], [.444],
  [`node50`], [24.75], [22.42], [−1.54], [.232], [−.397], [.365], [.414],
  [`node_gross`], [23.18], [21.79], [−1.86], [.281], [−.283], [.331], [.473],
  [`mean_gross`], [*22.81*], [*21.64*], [−1.54], [.278], [−.273], [.339], [.479],
  [`scatter_gross`], [23.02], [22.04], [−0.63], [.277], [−.310], [.351], [.533],
  [`baseline_gross`], [25.48], [23.45], [−9.33], [.113], [−.411], [.273], [*.570*],
  [`joint`], [*22.95*], [22.01], [−0.67], [.281], [−.286], [.351], [.533],
)
#note[前五个指标均为 H，其中前三列单位 W m⁻²，Bias 为模拟减观测，ubRMSE 为去除平均偏差后的均方根误差，R² 为 Pearson 相关系数平方。末两列为 ET、GPP 的 NSE。站间中位数不能用于逐站误差平方分解。]

== 哪些变化真正降低了 H 误差

+ `node`、`shortwave` 分别只开节点或守恒短波，Bias 方向相反。`shortwave_node` 同时开启，12/14 站 RMSE 下降；`combined` 再加无雪表皮，`node50` 仅增加迭代上限，二者都没有进一步降低总体 RMSE。偏差相抵不等于能量闭合。
+ `node_gross` 只在两项联用基础上改变 GPP 定义，H 不变。`mean_gross` 再平均子步，H 误差最低；`scatter_gross` 所有类型开启散射。`joint` 按首年组内 RMSE 配对差的中位数选择：H 不变差且 GPP 改善才开散射，此处分组参数下仅森林入选。
+ `joint` 相对 `baseline` 有 12 站 RMSE、10 站 ubRMSE 降低，但仍有 11 站 NSE 为负。长岭和临泽的 RMSE 分别增加 1.18 和 1.08 W m⁻²。与同为总同化和子步平均的 `baseline_gross` 相比，GPP 的 NSE 中位数反而低 0.037。

#decision[*结论：* 可保留方案用于对照；现有站点也参与了机制筛选，不是独立盲测。默认参数下没有植被组入选散射，`joint` 的 GPP NSE 仍由 0.436 降到 0.398，不能据此全站开启。]

#pagebreak()
= 09　可复现算例：节点两侧的热通量

*目的。* 不经过整年模拟、不读外部数据，直接比较 `solve_canopy_energy_balance!` 返回的参考高度感热和由末次叶温、导度、PAI 重建的叶面合计。人为指定两层面积和光合参数，以控制输入；不代表某一真实站点。以下代码可直接用 `julia --project=.` 运行。

```julia
using BEPS
v = ParamBEPS("CRO", "loam").veg
m = meteo_pack_jl(20.0, 50.0)
f = BEPS.Met(; Rs=600.0, Rln_in=350.0, Tair=20.0, RH=50.0, Prcp=0.0, Uz=3.0)
snow = (; perc_snow_o=0.0, perc_snow_u=0.0, frac_snow=Layer3(0.0),
    α_v_sw=Ref(0.9), α_n_sw=Ref(0.8), α_v=Layer3(0.1), α_n=Layer3(0.2))
geo = (; v.z_canopy_o, v.z_canopy_u, v.z_wind, v.Ω, v.kB_inv, v.rb_scale, v.ra_g_min,
    lai_o=2.0, lai_u=0.4, pai_o=2.5, pai_u=0.6, canopy_air_node=true,
    canopy_aerodynamic_resistance_share=0.0)
bio = (; v.g0_w, v.g1_w, Vcmax_sunlit=60.0, Vcmax_shaded=40.0)
for (maxn, atol) in ((10,0.02), (50,0.02), (50,1e-4), (100,1e-4), (200,1e-6))
    c = BEPS.LeafCache()
    c.Tc_old .= 19.5
    BEPS.lai2!(v.Ω, 0.6, 0.5, 0.2, 2.0, 0.4, c.LAI, c.PAI)
    r = BEPS.solve_canopy_energy_balance!(c, m, f, geo, snow, bio, Layer3(20.0),
        0.0, 0.6, 1.0, Layer2(0.0); maxn, atol, conserve_shortwave=true)
    Href, Tcan = r[5], r[6]
    Hleaf = m.ρₐ * m.cp * sum(c.Gh .* c.PAI .* (c.Tc_new .- Tcan))
    println((maxn, atol, Tcan, Hleaf, Href, Hleaf-Href))
end
```

#table(columns: (0.85fr, 1fr, 1.1fr, 1.3fr, 1.3fr, 1.2fr), align: right,
  [*maxn*], [*atol / °C*], [*节点温度 / °C*], [*叶面汇入*], [*节点输出*], [*差值*],
  [10], [0.02], [23.0130], [129.0134], [84.2298], [*44.7837*],
  [50], [0.02], [24.2830], [133.3785], [129.1676], [4.2109],
  [50], [0.0001], [24.4001], [133.8873], [133.6805], [0.2068],
  [100], [0.0001], [24.4057], [133.9121], [133.8909], [0.0212],
  [200], [0.000001], [24.4064], [133.9149], [133.9147], [0.0002],
)
#note[后三列单位均为 W m⁻²，差值按未舍入数值计算。`maxn` 是迭代上限，并非实际迭代次数。本试验使用无湿叶、无雪和无水分胁迫边界，未检验湿叶水汽守恒。]

== 验收含义

对接受的松弛更新，设 $Delta T_c=T_c-T_(c,"prev")$，则 $T_c^*-T_c=(1-lambda)Delta T_c/lambda$。相同温度增量在高导度下对应更大的热量残差。若迭代到限而回退，应直接用返回状态重算两侧通量，不宜再用这个增量关系估计残差。

两侧差值随上限和容差调整而显著缩小，说明当前输出对收敛设置敏感。建议增加独立的节点热量残差断言、到限标记与站点残差分布；不能直接用第 09 节的高迭代次数替换生产配置。节点—大气通量不含地表 H，比较时不得加上 `Qhg`。

#pagebreak()
= 10　验收记录与复核命令

== 本次已核验

在独立目录复制源码、工作区测试、驱动文件和环境，以 Julia 1.13.5 运行 `test/runtests.jl`，*1,298 项通过，无失败或异常*。未改动模型和测试。第 02、09 节为另行执行的诊断，不计入测试总数。第 08 节从既有逐站 CSV 复算，未在本次验收中重跑站点模拟。

#table(columns: (2.2fr, 3.5fr),
  [*证据位置*], [*可以确认的范围*],
  [`test/modules/test-Hs_physics.jl`], [密度随气压变化、输入异常、阻力稳定度排序、阻力分摊互斥、解析叶温平衡、低于 −200 的 H 不再被截断。],
  [`test/modules/test-energy-budget.jl`], [短波各层积分、低太阳高度角、层内散射、弱光和黑暗下总同化、无雪表皮收支、共享热节点恒等式、小时聚合与末态一致性。],
  [`test/modules/test-param.jl`、`test/test-beps_modern.jl`], [四类植被聚集指数、阻力参数与两种叶温策略。],
  [`test/test-beps_main.jl`、`test/modules/test-snowpack.jl`], [旧入口蒸发回归值更新；积雪两处精确相等改为相对容差 $10^(-13)$。测试全过不能据此宣称所有 Julia 与 C 输出一致。],
)

== 建议按以下顺序签认

+ *默认路径，待确认。* 核实第 02 节全年蒸发和平均 H 的变化来源；同一站点固定气压、Ω 和水分条件后，逐项区分阻力、叶温与去限幅影响。默认配置的回归值需给出物理解释。
+ *局部公式，可分项核对。* 气压换算、短波积分、湿叶权重、无雪表皮、总同化和子步平均分别核对量纲和单元测试。新选项默认关闭，不应随参数文件静默开启。
+ *公共节点，暂缓默认启用。* 补充第 09 节双侧热量测试与湿叶水汽收支，明确超限回退及非有限值处置；验证层间 H 与节点输出在约定误差内一致。
+ *跨站应用，待独立检验。* 固定比较口径，在未参与方案选择的站点检验 H、ET 与 GPP；同时标注通量观测闭合质量。不能用 H 改善替代碳水热联合验收。

== 复核命令（仓库根目录）

```sh
git diff --stat HEAD -- src/
git diff --no-color --no-ext-diff --full-index HEAD -- src/ | git hash-object --stdin
julia --project=. -e 'using Test; @testset "BEPS" begin include("test/runtests.jl") end'
typst compile Project_ChinaFlux/Plan/Hs_acceptance.typ
```

#note[如需重新计算第 08 节，在仓库根目录执行 `julia -t 12 --project=. Project_ChinaFlux/validate_Hs_energy.jl --group-params`。去掉 `--group-params` 复核默认参数。运行前备份原结果，以免覆盖历史对照。]

#note[本次差异的 Git blob 标识：`7befe4df4c6785e34744406f0e373f8ea9f5211d`。该值标识补丁内容而非提交；如不同，先核对换行及差异，再复核行号和数值。站点复现另需 ChinaFlux、CMFD 与历史参数，详见同目录 `Hs_energy.md` 及 `../validate_Hs_energy.jl`。]
