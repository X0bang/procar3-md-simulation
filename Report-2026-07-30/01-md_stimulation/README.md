# 01-md_stimulation 阶段性汇报 / Stage Report

**日期 / Date:** 2026-07-30 · **范围 / Scope:** `01-md_stimulation/` 子项目（T1–T4 四个 proCAR 跨膜三聚体的 500 ns
全原子 MD + 界面分析 + 序列层面正交打分 + 湿实验比对）

侧向组装 PMF（`02-umbrella_sampling/`）、CG 自发组装（`03-CG-MD/`）、单链插入 PMF（`04-`/`05-`）**不在本报告范围内**，
各自有独立报告。

Scope: the `01-md_stimulation/` subproject only — four 500 ns all-atom trimer runs, the interface analysis built on
them, the orthogonal sequence-level scores, and the comparison against wet-lab flow cytometry. The three sibling
subprojects report separately.

---

## 一句话结论 / Bottom line

**四条 500 ns 轨迹都收敛，四个设计的三聚化界面在 MD 里都是真实存在的物理界面（T1/T2/T3 晚期接触占有率 85% 以上，
T4 66%）——所以"表达差"不是"三聚体搭不起来"。真正跟湿实验表型对得上的两个指标都在装配之前：
T2 的 translocon 插入自由能明显最差（ΔGapp −2.10，四个里唯一接近临界）且极性斑块朝向脂膜暴露（164.7°）。
T4 是唯一一个"插得进去但装不牢"的构建体（ΔGapp 最好 −5.87，但界面占有率最低 0.665，且唯一有真正丢失的接触）。**

Four converged trajectories; all four designed interfaces are genuine physical interfaces in MD. Low surface
expression is therefore **not** explained by failure to trimerise. The two metrics that do track the wet-lab
phenotype both act **before** assembly: T2 has by far the worst predicted insertion free energy and a
lipid-exposed polar patch; T4 inserts best but packs worst.

---

## 图 1 主链 RMSD / Backbone RMSD

![Backbone RMSD](images/fig01_backbone_rmsd.png)

细淡线 = 逐帧原始数据，粗线 = 5 ns 居中滚动平均（本报告所有时间序列图都是这个约定）。
Thin pale line = raw per-frame data, bold line = 5 ns centred rolling mean (same convention in every time-series
figure here).

**看什么**：四条曲线都在 ~50 ns 内爬到各自平台并保持到 500 ns，没有任何一条出现持续漂移或后期跳变——
这是"轨迹可用"的前提条件，四个体系都通过。

**说明什么**：T2/T3 收敛在最低的位置（末帧 0.188 / 0.199 nm），T1 中等（0.335 nm），**T4 明显最高（0.480 nm）**，
且 T4 在 80–120 ns 之间有一次台阶式抬升后才稳定——说明 T4 的初始装配构象在膜里被明显重排过一次。
注意 RMSD 只是"整体偏离初始结构多远"，它把刚体漂移和内部构象变化混在一起，所以**不能单独用它判断界面稳不稳**，
后面图 7/图 8 的接触占有率才是界面判据。

**What it shows:** all four plateau within ~50 ns and hold; T4 sits highest and steps up once around 80–120 ns,
i.e. its starting packing gets rearranged in the membrane. RMSD alone conflates rigid-body drift with internal
change, so it is a trajectory-quality check here, not the interface verdict.

---

## 图 2 回转半径 / Radius of gyration

![Radius of gyration](images/fig02_radius_of_gyration.png)

**看什么**：三聚体整体的"松紧"。四个体系都是平的，没有单调膨胀——没有一个三聚体在 500 ns 里散开。

**说明什么**：稳定值 T1 1.418 < T2 1.432 < T3 1.482 < T4 1.593 nm。**T4 最"胖"**，跟它 RMSD 最高、
后面界面占有率最低是同一个现象的三种测法：T4 的三条链彼此贴得最松。注意这个排序**部分**来自链长差异
（T1 29 / T2 30 / T3 30 / T4 31 aa），所以 T4 比 T1 大是预期的，但 0.17 nm 的差距大于单纯多两个残基能解释的量。

**What it shows:** no trimer expands; T4 is consistently the loosest packed. Part of the T1→T4 trend is chain
length (29→31 aa), but the T4 offset is larger than length alone accounts for.

---

## 图 3 埋藏界面面积 / Buried interface area

![Buried interface area](images/fig03_buried_interface_area.png)

埋藏 SASA = 三条链单独存在时的表面积之和 − 三聚体的表面积，即"因为组装而被藏起来的面积"。
Buried SASA = sum of the three isolated-chain areas minus the complex area, i.e. the area hidden by assembly.

**看什么**：曲线是平的还是往下掉。四个都平——界面没有在 500 ns 里逐渐剥开。

**说明什么**：平台值 **T2 35.8 > T1 26.3 > T3 24.0 > T4 19.1 nm²**。
⚠️ **这里有个非常重要的陷阱**：T2 埋藏面积最大，但 T2 的湿实验表达是四个里最差的。
**埋藏面积衡量的是界面的"占地面积（footprint）"，不是"结合强度"**——T2 是一大片 Ala 小侧链构成的宽而浅的面，
T3 是一小片芳香环构成的窄而深的面。原子级 PMF（`02-umbrella_sampling/`）算出的结合井深恰好是反过来的
（T3 > T2），所以**不要用埋藏面积去排组装强度**。

**What it shows:** all four hold flat, so no interface peels apart. But note the trap: T2 buries the most area
yet expresses worst. Buried area measures interface *footprint*, not binding strength — T2 is a broad shallow
Ala-rich face, T3 a narrow deep aromatic one, and the atomistic PMF ranks well depth the other way round
(T3 > T2). Do not rank assembly strength by buried area.

---

## 图 4 螺旋交叉角 / Helix crossing angle

![Helix crossing angle](images/fig04_helix_crossing_angle.png)

三对螺旋（A-B / B-C / A-C）主轴之间夹角的平均值，主轴用核心 CA 原子做 SVD 拟合，两端各去掉 3 个同源建模的 junction 残基。
Mean of the three pairwise angles between helix principal axes; axes fitted by SVD on core CA atoms with 3
homology-modelled junction residues trimmed at each end.

**看什么**：稳定在某个值 = 三条链的相对取向被锁住了；持续变化 = 还在重排。四个都锁住了。

**说明什么**：平台值 **T2 20.5° < T1 44.0° < T3 50.8° < T4 58.6°**。
T2 接近平行堆叠（20°），T4 是明显的大角度交叉（59°）。这跟界面化学一致：T2 靠一整片小侧链平行贴合，
T4 靠混合的 Gly/支链/芳香在交叉处堆积。**T4 的高交叉角 + 最松的 Rg + 最低的接触占有率是自洽的一套图像。**

**What it shows:** each system locks into its own orientation. T2 packs nearly parallel, T4 crosses steeply,
consistent with their interface chemistry and with T4 being the loosest system on every other measure.

---

## 图 5 逐残基波动 / Per-residue RMSF

![Per-residue RMSF](images/fig05_per_residue_rmsf.png)

三条链**分开画**（不取平均，这是本项目的固定做法，为了能看见对称性破坏）；橙色竖条 = 下一节静态判定出的界面残基。
Three chains plotted **separately**, never averaged — a standing convention here so that symmetry breaking stays
visible. Orange bands mark the designed interface residues determined in the next section.

**看什么**：两端高、中间低的"U 形"是跨膜螺旋的标准形态（末端 junction 自由摆动，膜内核心被锁住）。四个体系都是这个形态。

**说明什么**：
- **橙色带基本都落在 U 形的谷底**——界面残基正是波动最小的那些残基，这是静态判定的第一个独立印证（量化见图 9）。
- **三条链的曲线重合程度是个额外信号**：T2/T3 三条线几乎完全重叠（C3 对称性保持得最好）；
  **T1 的 chB（浅蓝）在 N 端 1–8 位明显低于 chA/chC**；T4 三条线在 9–18 位分岔最明显。
- T1 第 1 位残基 chA/chC 的 RMSF 高达 0.39/0.31 nm 而 chB 只有 0.11 nm——N 端 junction 的行为在三条链之间**不对称**。

**What it shows:** the standard TM-helix U shape everywhere; interface residues sit in the trough, independently
supporting the static determination. Chain-to-chain overlap is itself informative: T2/T3 nearly perfect, T1's
chain B deviates at the N-terminal junction, T4's three chains diverge across the interface region.

---

## 图 6 静态界面判定 / Designed interface residues

![Designed interface residues](images/fig06_static_interface_residues.png)

**方法**：用建模完成、**未插膜、严格 C3 对称**的原始设计装配结构（单帧），以 **0.40 nm 重原子最近距离**为**唯一**判据。
"哪些残基构成界面"这个问题由设计模型回答，MD 只负责评价这些残基的行为——两步严格分开，不允许用 MD 结果反过来挑残基。

**Method:** interface membership is decided on the static, pre-membrane, exactly C3-symmetric design model with a
single 0.40 nm heavy-atom criterion. MD only *evaluates* those residues; it never selects them.

**三格分别说明什么**：
- **左（界面规模）**：T1 11 个（占链长 38%）、**T2 18 个（60%，最大）**、T3 11 个（37%）、T4 10 个（32%，最小）。
- **中（接触紧密度）**：每个点是一个界面残基的三链平均最近距离，黑横线是中位数，红虚线是 0.40 nm 判据。
  四个体系的**中位数几乎一样**（0.348–0.358 nm），但 **T1 底部有一簇 0.245 nm 的极近接触——就是 Gly-zipper 核心
  G13/G14/G17**，是四个体系里最紧的单点。T2 的 18 个残基分布最宽（0.315–0.395），印证"宽而浅"。
- **右（C3 对称性自检）**：三条链各自独立算出的距离，最大差异 ≤ **2.7 × 10⁻⁴ nm**。
  这不是科学结论，而是**方法正确性的自检**：证明读进来的确实是严格三重对称的设计模型，判定脚本没有链间错位。

**What the three panels show:** interface size (T2 largest at 60% of the chain, T4 smallest); contact tightness
(medians essentially identical, but T1 carries the single tightest cluster — the G13/G14/G17 Gly-zipper at
0.245 nm); and a C3 self-check confirming the three chains agree to <3e-4 nm, i.e. the pipeline reads a truly
symmetric model.

---

## 图 7 逐残基接触占有率 / Contact occupancy per residue

![Contact occupancy per residue](images/fig07_contact_occupancy_per_residue.png)

把上一节的静态残基列表放到 500 ns 轨迹上逐帧追踪，**三条链分开**。占有率 = 该残基与邻链保持 <0.40 nm 接触的帧数比例；
这里画的是晚期窗口（400–500 ns）。虚线 = 该体系全部残基的均值。**叉号 = 占有率为 0**（柱高为零会看不见，特意标出）。

Per-frame tracking of the static residue list over 500 ns, per chain. Occupancy = fraction of frames within
0.40 nm of a neighbouring chain, late window 400–500 ns. Dotted line = system mean; **x = zero occupancy**.

**说明什么**：
- **T1/T2/T3：绝大多数残基占有率 ≥0.95**，界面是真的被保持住的，不是松散贴着。
  T1 的 Gly-zipper（G13/G14/G17）在三条链上都是 ~1.00，全程锁死。
- **T2 有一段中部残基（res10/11/17/18）占有率只有 0.15–0.63**——18 个残基里有一部分其实是"边缘 footprint"
  而非稳定接触，再次说明 T2 的界面大但不紧。
- **T4：10 个残基里 7 个 chain-残基组合掉到 0**（叉号），其中 2 个是真正的"丢失"（早期 >70% → 晚期 <20%）：
  chC 的 res8（0.933 → 0.000）和 chA 的 res17（0.754 → 0.000）。**这是四个体系里唯一出现真正接触丢失的一个。**
- ⚠️ **T1 也有 2 个零占有率格子（chB 的 res16 和 res20），但它们不算"丢失"**——因为早期占有率本来就只有
  0.135 / 0.293，即这两个接触**从一开始就没在 chB 上形成**，不是形成后断掉的。
  这个区分很重要：T1 的问题是"某条链的某个接触一直没搭上"，T4 的问题是"搭上了然后断了"。

**What it shows:** T1/T2/T3 hold nearly all contacts (T1's Gly-zipper at ~1.00 on all three chains); T2's large
interface includes several loose peripheral residues; T4 is the only system with genuinely *lost* contacts
(chC res8, chA res17). T1's two zero cells were never formed in the first place (early occupancy 0.14/0.29) —
a different failure mode from T4's.

---

## 图 8 接触占有率汇总 / Contact occupancy summary

![Contact occupancy summary](images/fig08_contact_occupancy_summary.png)

**左（早期 vs 晚期）**：0–100 ns 与 400–500 ns 的均值对比。**四个体系的早晚两个窗口几乎完全一样**
（T1 0.869→0.864，T2 0.849→0.853，T3 0.846→0.862，T4 0.659→0.665）——界面在头 100 ns 就定型了，
之后 400 ns 没有系统性的持续退化。这条比"末帧 RMSD"更能说明"结构真的稳"。

**中（分布）**：小提琴图显示每个体系全部（链×残基）占有率的分布。T3 的分布最集中在高位（下缘 0.40，
没有任何一个接触掉进红线以下），T1/T2/T4 都有低占有率的尾巴。

**右（逐链对称性）**：三条链各自的晚期均值，上方标注三链之间的极差。
**T3 极差仅 0.022、T2 0.052 —— C3 对称性在 500 ns 后保持得最好；T1 极差 0.205 最大**（chA 0.984 但 chB 只有 0.779），
**T4 0.163**（chC 只有 0.575）。

**说明什么**：这一格是本轮唯一的"新"发现——**如果只看三链平均值，T1（0.864）看起来是四个里最好的；
但逐链看，T1 的 chB 明显掉队，其对称性反而是四个里最差的。** T3 才是"平均值高 + 三条链一致"的那个，
跟 T3 湿实验表现最好方向一致。这也再次说明本项目坚持"三条链分开算、不取平均"是对的。

**What it shows:** early and late windows are essentially identical in all four systems — the interface sets
within 100 ns and does not degrade. Per chain, though, T1's apparent top ranking hides a laggard chain B
(0.984 vs 0.779, spread 0.205), while T3 is both high and symmetric (spread 0.022). Averaging over chains would
have hidden this — the reason this project never averages them.

---

## 图 9 界面 vs 非界面 RMSF / Interface versus non-interface RMSF

![Interface versus non-interface RMSF](images/fig09_interface_vs_noninterface_rmsf.png)

误差棒 = 标准误；柱上数字 = 界面/非界面比值（越小 = 界面被锁得越紧）。
这项**不需要新算任何东西**，直接复用已有的 `rmsf_ch{A,B,C}.xvg`，按静态界面列表切分。

**看什么**：所有四个体系，界面残基的 RMSF 都低于非界面残基——**独立地印证了静态判定不是空的**。
RMSF 是完全独立算出的量（没有用到任何接触距离信息），能对得上就是一个有分量的交叉确认。

**说明什么**：比值 **T2 0.56（锁得最紧） < T1 0.66 < T3 0.75 < T4 0.84（最松）**。
T4 的界面残基只比非界面残基稳 16%，进一步支持"T4 界面 packing 最弱"。
注意 T2 在这项上最好，但 T2 湿实验最差——**再次提醒：装配质量与表达量是两条正交的轴**，T2 的短板不在装配。

**What it shows:** interface residues are less mobile than non-interface residues in all four systems, an
independent cross-check of the static determination (RMSF uses no contact-distance information). Ratios:
T2 0.56 tightest → T4 0.84 loosest. T2 scoring best here while expressing worst is itself the point —
assembly quality and expression are orthogonal axes.

---

## 图 10 预测的膜插入自由能 / Predicted insertion free energy

![Predicted insertion free energy](images/fig10_insertion_free_energy.png)

ΔG Prediction Server（dgpred.cbr.su.se，Hessa/von Heijne 基于 Sec61 translocon 的生物学疏水性标度）。
蓝 = 提交整段设计序列；浅蓝 = 打开 "allow subsequence"，由服务器自动搜索最优疏水窗口。
越负 = 越容易被 translocon 识别并插入 ER 膜。

**说明什么**：
- **T2 明显最差（−2.10，比第二差的 T1 还差 1.17 kcal/mol）**，直接对应湿实验里 T2"蛋白产量正常、
  但表面运输断崖式最差（0.050%）"的表型。T2 的 TM 段里埋了一个 ASP3，插入受罚。
- **打开 allow subsequence 后排名完全不变**（T4 > T3 > T1 >> T2），T2 与 T1 的差距也基本不动
  （1.17 → 1.04 kcal/mol）→ 说明 T2 的插入劣势**不是序列边界选取的假象**，
  是氨基酸组成本身对 translocon 不友好，是稳健结论。
- 共同规律：四个体系的最优窗口都会同时"掐头去尾"——N 端去掉 2–3 个残基（T1/T2 的 AAD、T3/T4 的 P）、
  C 端至少去掉那个 G（T3 还多去掉 KR）。**设计时两端加的 junction 残基，对插入效率一致地是拖后腿的。**
- ⚠️ **诚实的边界**：文献里 ΔGapp > +1.4 kcal/mol 才算插入失败的临界值，四个体系（−2.1 到−5.9）**都远在临界值以下**，
  所以严格讲**没有一个体系"插不进去"**。这项指标只能支持**相对**排序（T2 最吃力），不能说 T2 插不进膜。

**What it shows:** T2 is clearly the worst inserter (−2.10 vs −3.28 for the next worst), matching its
catastrophic surface trafficking; the ranking survives the allow-subsequence robustness check, so it is a
sequence-composition effect, not a boundary artefact. Honest caveat: the literature failure threshold is
ΔGapp > +1.4, and all four sit far below it — this metric supports *relative* ranking only.

---

## 图 11 极性斑块朝向 / Polar patch orientation

![Polar patch orientation](images/fig11_polar_patch_orientation.png)

动机来自 Briant et al. 2017 *PLoS One*：ER/Golgi 的 Rer1 质控系统会识别跨膜螺旋上**暴露在脂质里**的极性/带电斑块，
把蛋白回收掉。方法：复用静态装配模型，SVD 拟合螺旋轴，从真实 3D 坐标算每个残基绕轴的方位角，
再算"极性残基聚集方向"与"三聚体界面方向"的夹角。**0° = 极性斑块朝向界面（被三条链互相保护）；
180° = 正对脂膜（暴露）。**

**说明什么**：**T2 同时踩中 Rer1 的两个识别特征**——极性/带电残基最多（7 个，含 Y13/Y14 两个酪氨酸），
且这片斑块的朝向是 **164.7°，几乎正对着界面的反面**，即暴露在脂质环境里。
T1 相反（3 个残基、11.9°，被界面挡住）。T4 34.2° 偏保护侧，T3 82.4° 居中。

这是一个**独立于 ΔG 之外**、机制上讲得通的 T2 专属信号，方向与 T2 表面运输最差一致。
⚠️ 局限：这只是几何相符，**没有做任何 Rer1 结合实验或计算**，属于"提出机制假说"级别的证据，不是证明。

**What it shows:** T2 hits both Rer1 recognition features at once — the most polar/charged residues (7, including
Y13/Y14) clustered at 164.7°, i.e. facing the lipid rather than the shielding interface. T1 is the opposite
(3 residues, 11.9°, shielded). This is an independent mechanistic hypothesis for T2 that points the same way as
its trafficking defect — geometric coincidence only, with no Rer1 binding calculation behind it.

---

## 图 12 AlphaFold-Multimer 组装置信度 / AlphaFold multimer ipTM

![AlphaFold multimer ipTM](images/fig12_alphafold_iptm.png)

T1–T4 × monomer/dimer/trimer 共 12 个作业（本地 `alphafold/2.3.2`，全库），取 5 个模型里最好的那个的 ipTM。
灰虚线 0.5 = 通常认为界面预测可信的下限。

**说明什么**：
- **除 T2 trimer（0.693）外，全部 ipTM 都 <0.5，落在低置信区**——所以这项整体上**只能当探索性旁证**。
- 更麻烦的是**方向反了**：湿实验最差的 T2 反而拿到了最高的 trimer ipTM（0.693），而表现最好的 T3 只有 0.379。
- 我的解读：AlphaFold-Multimer **完全不建模膜环境**，对跨膜螺旋寡聚它只能靠序列共变/一般 packing 偏好打分，
  而 T2 那种"大片 Ala 小侧链平行贴合"恰好是它最容易给高分的图案。**这项不应该进入结论链**，
  记录在这里是为了留档"我们查过了、方向不符、原因是什么"，避免以后重复踩。

**What it shows:** every ipTM except T2's trimer falls below the 0.5 confidence floor, and the ranking is
*inverted* relative to wet lab (worst performer T2 scores highest). AlphaFold-Multimer models no membrane, and
T2's broad parallel Ala face is exactly the pattern it over-rewards. Recorded as a checked-and-rejected signal,
not part of the conclusion chain.

---

## 图 13 湿实验流式结果 / Wet-lab flow cytometry

![Wet-lab flow cytometry](images/fig13_wetlab_expression.png)

数据由湿实验方提供（Emma），原始表见 `../../01-md_stimulation/analysis_common/results.md` §5。
中间格是对数轴（T2 与其他体系差两个数量级，线性轴会看不见）。

**三格连起来读，这是整个项目的问题定位链**：
1. **左（蛋白产量，TMRM+）**：T1 74.1% ≈ T2 73.4% ≈ T3 73.1%，T4 略低 65.9%。
   **蛋白确实被正常合成出来了** → 问题不在转录/翻译。
2. **中（表面运输，CAR+ gate%）**：T3 15.0% ≫ T1 2.56% > T4 1.62% ≫ **T2 0.050%**。
   **问题被精确定位到"合成之后"这一段**：膜插入 / 折叠 / 质控 / 转运。T2 相对 T3 差了 300 倍。
3. **右（表面表达强度，strepMAB Geo Mean，以阳性对照 2543 为 100%）**：**T3 13.9% ≈ 母版 proCAR3 13.8%**
   （红虚线）> T1 8.1% > T4 6.0% > T2 3.1%。**T3 基本完全恢复到了母版水平。**

**⚠️ 一条必须记住的解释限制**：strepMAB 检测的是**线性肽表位、逐链识别**，它**对"有没有组装成三聚体"是盲的**——
单体插到膜上不组装，照样发荧光。所以**流式数据不能用来验证组装**，它测的是"表面上有多少条链"。
要测三聚化需要 FRET/BRET、BN-PAGE、交联或分子亮度法。

**What it shows:** the localisation chain. Protein is made normally in T1/T2/T3 (so the defect is
post-synthesis); surface trafficking then separates them by up to 300-fold (T3 15.0% vs T2 0.050%); and T3's
surface intensity recovers essentially to the parental proCAR3 level. Critical caveat: strepMAB reads a linear
per-chain epitope and is **blind to trimerisation** — these data measure how many chains reach the surface, not
whether they assembled.

---

## 图 14 全指标排名总览 / Rank overview

![Rank overview](images/fig14_metric_rank_overview.png)

七个指标 × 四个体系，格子里是排名（1 = 该指标下最好，深蓝好、深红差）。
"Insertion drive" = −ΔGapp；"Backbone rigidity" = −末帧 RMSD；"Polar patch shielding" = −极性斑块夹角。

**读出三件事**：
1. **前两行（湿实验）与第三行（插入自由能）方向一致**：T2 在三行里都是第 4（最差），T3 都在前 2。
   **插入这一步能解释 T2 的失败。**
2. **第 4–6 行（MD 装配质量）与湿实验不同调**，甚至部分反向：T2 的埋藏面积和主链刚性都排第 1。
   **装配质量与表达量是两条正交的轴** —— 这是本轮最重要的结构性认识。
3. **T4 是唯一一个"插入排第 1、装配排第 4"的构建体**：它插得进去，但装不牢。
   而 T4 的湿实验表达只排第 3——**这是插入自由能解释不了的那部分**，也正是
   `04-umbrella_sampling-single-helix/05_analysis/R0_report_2026-07-29.md` 独立得出的同一个结论
   （"疏水性能解释 T1/T2/T3，但在最疏水的 T4 上崩掉；限速步不只是插入"）。

**⚠️ 统计上的诚实说明**：**n = 4，本图只做描述性的秩比较，不做相关性检验。**
在 n=4 时，24 种随机秩排列里有 83% 都能通过"去掉某一个点"造出 |ρ|=1 的完美相关，所以任何
"去掉 T4 后相关性完美"这类论证都**没有证据价值**（这个反例是 `04-` 子项目实测出来并据此撤回过一个结论的）。
这里只陈述秩序，不宣称显著性。

**What it shows:** (1) wet-lab rows and insertion free energy agree — insertion explains T2; (2) the MD assembly
rows do *not* co-vary with expression and partly invert it — assembly quality and expression are orthogonal
axes, the key structural insight of this pass; (3) T4 alone is rank 1 on insertion and rank 4 on assembly, the
residual that insertion free energy cannot explain — independently the same conclusion reached in the `04-`
subproject's R0 report. **Statistical caveat: n = 4, descriptive ranks only, no correlation testing** — with
n=4, 83% of random rank permutations admit a leave-one-out subset with |ρ|=1, so such arguments carry no
evidential weight.

---

## 数据与复现 / Data and reproduction

```bash
# 全部图片一键重跑（只读已算好的数据，不重跑 GROMACS，随时可安全执行）
# regenerate every figure; reads pre-computed data only, never re-runs GROMACS
cd Report-2026-07-30/01-md_stimulation
~/.conda/envs/md_env/bin/python3 script/make_report_figures.py
```

| 内容 | 位置 |
|---|---|
| 本报告图片 | `images/fig01…fig14.png` |
| 本报告导出的数值表 | `tables/*.csv`（静态界面汇总、界面/非界面 RMSF、逐链占有率、流式数据、排名矩阵） |
| 绘图脚本 | `script/make_report_figures.py`（用 `.procar3-root` 标记自动定位项目根，可随项目整体移动） |
| 原始逐帧数据 | `../../01-md_stimulation/trimer{1..4}/analysis/*.{xvg,csv}` |
| 静态界面判定原始输出 | `../../CHARRM-GUI-v2/charmm-gui-proCAR_T*/analysis/static_interface_contacts.csv` |
| 完整方法记录（含每步"为什么这么做"） | `../../01-md_stimulation/analysis_common/analysis-method.md` |
| 完整结果文字版 | `../../01-md_stimulation/analysis_common/results.md` |
| 逐体系可执行 notebook | `../../01-md_stimulation/analysis_common/trimer{1..4}/T*_stability_analysis.ipynb` |

---

## 本子项目还没做的 / Still open in this subproject

来自 `analysis_common/next-steps-plan.md`，均为低成本、可复用现有数据的补充项，目前**都没开始**：

1. 确认 proCAR 设计是否源自 Chen et al. 2022 *eLife*（若是，dsTβL scale 可能比 dgpred 更贴合原始设计逻辑）
2. 疏水失配分析（OPM/PPM 查 ER/Golgi/PM 经验膜厚，对比各体系实测疏水核心长度）
3. 已知出口/滞留基序筛查（纯序列检查，无需新工具）
4. TMDOCK / PREDDIMER / CATM 两两对接交叉验证界面残基列表
5. TOPCONS 拓扑可靠度打分

**范围外但相关**：本报告图 3 和图 14 都指向"埋藏面积 ≠ 结合强度"，该问题的正解在
`02-umbrella_sampling/`（原子级 PMF，井深排序 T3 > T2 > T1 > T4）——但该 PMF **尚未收敛**
（尾部未压平、每体系 8–12 对窗口重叠 <0.10），补齐窗口后才能定稿。
