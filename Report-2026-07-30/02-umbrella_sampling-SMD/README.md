# 伞形采样阶段性汇报 / Umbrella-Sampling Stage Report
**日期 Date:** 2026-07-30
**范围 Scope:** `02-umbrella_sampling/` — 膜内三聚体组装自由能(ΔG_assembly, PMF),T1–T4 四体系。
**作者 / 生成:** 本报告图表均由真实数据自动生成(脚本见文末"数据来源")。

---

## 一句话结论 / Bottom line

> **流程是标准的、可引用的;但当前结果的绝对深度不可用(比文献深 3–10 倍,是 30ns 短窗的非平衡迟滞假象)。目前唯一稳健的科学结论是:接触区界面强度 T2 最强、T4 最弱,且被独立的 SMD 破裂力印证;T3"总深度第一"是尾部未收敛造出来的假象。**
>
> The workflow is standard and citable; but the current **absolute** PMF depths are unusable (3–10× deeper than any published TM-helix association ΔG — a hysteresis artifact of 30-ns windows). The only robust conclusion so far: **T2 has the strongest contact interface, T4 the weakest** (corroborated by the independent SMD rupture force); **T3's "deepest overall" rank is a tail-convergence artifact.**

**进度 / Status:** 平衡 ✅ → SMD ✅ → 24–29 窗/体系 × 30ns ✅ → WHAM ✅ → **核查发现收敛问题 ⚠️(本报告)** → 待定:补窗(方案A)或直接写相对结论(方案C)。

---

## 0. 我们在测什么 / What is being measured

反应坐标 = 链 A 螺旋核心与 B+C 合并核心之间的**膜平面内(xy)COM 距离**(`pull-coord1-dim = Y Y N`,排除膜法线 z),测的是 **A + BC → ABC**(单体+二聚→三聚)这一步的自由能。方法 = **SMD 探路 → 沿路开伞形窗 → `gmx wham` 拼 PMF**,CHARMM36m + WYF,GROMACS 2024.2。

### 方法示意图(二维双视图)/ Schematic, 2D two-view
![Fig 0](images/fig0_schematic.png)

**解释:** 用真实 T1 平衡结构画。**左=侧视**(沿膜平面看):三条 TM 螺旋 A/B/C 竖直跨越脂双层(灰点=磷脂磷原子,勾出上下两层),红色水平箭头强调**拉伸在膜平面内进行**(不动垂直方向 z)。**右=俯视**(沿膜法线往下看):蓝 × = 链 A 的 COM,棕 × = B+C 合并 COM(即 pull 组 `BCc`),天然间距 d0 = 0.75 nm;红箭头 = SMD 拉伸方向 = 反应坐标(A–BC 面内距离);**29 个蓝色圆环 = 伞形采样窗口位置**,每个窗把链 A 的 COM 用谐振弹簧钉在该处,沿路径一路铺到 ~4.5 nm。

### 方法示意图(三维模型)/ Schematic, 3D model
![Fig 0b](images/fig0b_schematic_3d.png)

**解释:** PyMOL 卡通渲染的**同一初始态**(真实 T1 坐标)。三根螺旋(A 蓝、B 橙、C 浅蓝)竖直跨越上下两层半透明脂膜(灰板 = 上/下小叶)。红箭头 = 面内拉伸方向;**蓝色球串 = 29 个伞形窗**,沿反应坐标从三聚体旁依次向外铺开——每个球就是"把链 A 的 COM 钉在该距离"的一个采样窗。直观展示:**把链 A 沿膜平面从 BC 二聚体旁拉开,并在沿途布一整串采样"伞"**。

---

## 1. SMD 拉伸:力–距离曲线 / SMD force–distance curves
![Fig 1](images/fig1_smd_force.png)

**解释:** 恒速 SMD 把链 A 从 B+C 沿面内方向拉开(0.5 nm/ns,k=1000),四体系各一格,浅色=原始每帧力,深色=50 帧平滑。虚线标出**破裂力峰值**(拉开接触瞬间的最大抵抗)。

- 峰值排序 **T2(1001) > T1(717) > T3(642) > T4(524)** kJ/mol/nm——预示接触界面强度 T2 最强、T4 最弱。
- 起始间距 T1/T2≈0.7、T3≈0.9、T4≈1.15 nm(T4 天然贴合最松)。曲线均单调拉到 4.5–5 nm,可作开窗路径。
- ⚠️ **破裂力是非平衡代理量,不是 ΔG**——只看趋势。注意 T3/T4 有二级峰(螺旋滑过时的二次接触),T2/T1 是干净单峰。

---

## 2. 全程 WHAM PMF / Full-pull PMF, all four systems
![Fig 2](images/fig2_pmf_full.png)

**解释:** 四体系 `gmx wham` 出的 PMF(已平移使阱底=0)。图例给出"深度"(最高点−阱底)。

- 深度 **T3(302)>T2(265)>T1(210)>T4(175)** kJ/mol,即 72/63/50/42 kcal/mol。
- ⚠️ **致命问题:灰色区(r>2.5nm)的尾部一直在爬、从不走平**——没有"完全分离"的参考态,所谓"深度"一大半是尾巴斜率×拉伸距离堆出来的,不是真正的结合能。这直接导致下面第 3、7 张图的问题。

---

## 3. 排序随截断漂移:T3 的第一是假的 / Ranking migrates with cutoff
![Fig 3](images/fig3_ranking_migration.png)

**解释:** 只算到某个距离截断处的累积深度 G(cut)−G(min),看不同截断下四体系的排序(每档底部标了当档排序)。

- **接触阱(<1.5nm):T2 > T1 > T3 > T4**——和 Fig 1 的 SMD 破裂力排序**一字不差**,两种独立方法互相印证,这段可信。
- 一旦把未收敛的尾巴算进来(→full),**T3 才从倒数反超到第一**。可见 **T3 的"最深"完全靠尾部虚高**,不是真的结合最强。
- **T2 最强、T4 最弱在所有截断下都稳定**——这是跨口径、跨方法唯一稳健的结论。

---

## 4. 窗口滑移:k=1000 压不住陡内壁 / Windows slid off-center
![Fig 4](images/fig4_window_drift.png)

**解释:** 每个窗"设定中心"(x)对"实际平衡落点"(y),虚线 y=x 表示没滑移。点落在**线下方**=窗滑向了接触基态。

- 内壁附近大量窗**下滑 0.2–0.3 nm**(如 T1 本该 1.10nm 的落到 0.81nm),而 σ 只有 ~0.03——是"被推离中心的窄高斯",说明**弹簧太软(k=1000)、内壁太陡(力≈290 kJ/mol/nm)**。
- 后果:窗都挤到基态、**中间留下没人采样的空洞**(见 Fig 5)。这是当初我"中点补窗、默认 k"方案被否的根因——补的新窗会照样滑走。

---

## 5. 相邻窗直方图重叠与空洞 / Adjacent-window overlap & gaps
![Fig 5](images/fig5_overlap_gaps.png)

**解释:** 每体系按窗实际落点排序,画相邻窗的直方图重叠系数 vs 中点距离。点线=0.10 判据;**红 × = 重叠<0.10 的空洞**——WHAM 在这些地方是"硬插值未采样区",阱区能量因此没被真正定死。

- 致命近零缝(重叠≈0.00):T1 的 0.81↔1.18、T2 的 1.05↔1.28 与 1.50↔1.70、T3 的 1.09↔1.33。
- 每体系 well 区弱缝数:T1=2、T2=2、T3=3、T4=2。**重叠达标是 WHAM 正确性的硬门槛**(Kästner 2011),现在不达标。

---

## 6. 补窗方案:17 个高 k 新窗 / Gap-fill plan (route A)
![Fig 6](images/fig6_fill_plan.png)

**解释:** 每行一个体系,圆点=现有窗实际落点,**红星=拟新增窗**(放在实际空区、k 提到 5000 才压得住),右端标补窗数。共 **T1+5 / T2+4 / T3+5 / T4+3 = 17 个**新窗(30ns 各),接在现有窗号末尾、不动旧窗。

- 作用:消除 Fig 5 的插值空洞,让**接触区 PMF 形状**变干净、重叠达标。
- ⚠️ **局限(关键):补窗只修"插值空洞",不修"迟滞/收敛"**(见 Fig 7)——补完绝对深度仍偏高,连相对排序也需额外的双向/收敛验证才敢下定论。

---

## 7. 量级对照:比文献深一个数量级 / Magnitude reality check
![Fig 7](images/fig7_magnitude_check.png)

**解释:** 我们的深度(浅蓝=接触区<1.5nm,深蓝=全程)对比文献 TM 螺旋缔合自由能(红带 ≈4–12 kcal/mol,红虚线=glycophorin A 实验 −5.7)。

- 文献 TM 螺旋缔合只有**个位数 kcal/mol**;我们全程 42–72、接触区 5–33 kcal/mol,**深 3–10 倍**。
- 这是**非平衡迟滞的指纹**:膜内脂质回填被拉开的界面是 µs 级慢过程,30ns/窗根本填不满,"拉的功"被当成了自由能(Neale & Pomès 2011;Domański 2017)。**只有 T4 的接触区(5.2 kcal/mol)落进了文献区间**,其余偏高。

---

## 8. 方法是否标准?文献判断 / Is the method standard? (literature)

**深度检索结论:流程标准且可引用;弱点在"1D 面内距离 CV + 单向 30ns 窗",这是近十年 TM 组装 PMF 文献公认收敛不足之处。**

**支持流程标准性的经典文献:**
- Torrie & Valleau 1977（伞形采样原始）;Kumar et al. 1992（WHAM）;Hub, de Groot & van der Spoel 2010（`gmx wham`,DOI 10.1021/ct100494z）;Park & Schulten 2003/2004（SMD 驱动 RC）;Lemkul & Bevan LiveCoMS 2018（"拉链→开窗→gmx wham"社区标准教程,和我们几乎一致)。
- 膜内先例:Hénin-Pohorille-Chipot 2005（GpA TM 二聚 PMF）;NanC 二聚 PMF, PLoS CB 2013;Domański 2017（JPCB, DOI 10.1021/acs.jpcb.6b08445)/2020（PLoS CB, DOI 10.1371/journal.pcbi.1007919）。
- 逐级分解 A+BC→ABC:Barducci-Parrinello 2013(PNAS, foldon 三聚体,折叠→二聚→二聚+单体成三聚)。

**文献指出的弱点(审稿人会打的点):**
1. **1D COM 距离是弱 CV**——分不清天然/非天然堆积、采不到交叉角/转角,给出迟滞不收敛 PMF(Domański 2017/2020;Majumder & Straub 2022, DOI 10.1021/acs.jctc.2c00106;JCTC 2023 严格框架 DOI 10.1021/acs.jctc.3c00941,GpA 得 −10.7 kcal/mol 与实验吻合)。
2. **单向 SMD 开窗 + 30ns 太短**——主流要**双向(抱紧/分离两端各起、看 PMF 重合)和/或副本交换伞采样(REUS)**;**重叠达标是必要不充分**(Best/Sansom)。
3. **修正**:2D Jacobian 系数应为 **1(+kT·ln r)**(不是 2);须加 **2D 面浓度标准态**再与实验/dgpred 比。
4. **排除 z、用 xy 面内距离**:物理正确、标准做法(测面内靠近,不是垂直逃逸)。✅

---

## 9. 结论与下一步 / Conclusion & options

**已确立(稳健):** T2 接触界面最强、T4 最弱(SMD 与接触区 PMF 双证);T3 的总深度第一是尾部假象;绝对 ΔG 当前不可报。

**三条路:**
- **C(最省·纯定性):** 不再投机时,直接用"接触区相对排序 + SMD"写半定量结论(T2最强/T4最弱),全程标注未收敛、引上述文献。
- **A(推荐·相对):** 补 17 高 k 窗(~1.5 天机时)+ **加一道双向收敛抽查**(1–2 体系从分离态反向开几个窗、看正反 PMF 是否重合)→ 给出可辩护的接触区**相对排序**。恰好匹配"T1–T4 相对比较、argue 插入 vs 组装"这个项目目标。
- **A-plus(能扛审稿的绝对值):** REUS + 第二个 CV(交叉角)+ 更长窗 + Jacobian + 2D 标准态,数天–数周方法级重做。除非审稿点名,暂不建议。

**顺带无争议修复:** `04_run_wham.slurm` 补 `-temp 310.15`(现按默认 298K 跑,全局能量差 ~4%)。

---

## 附:数据来源与脚本 / Data provenance
- SMD:`02_smd/T{1-4}/{pullx,pullf}.xvg`, `smd.mdp`
- 窗口:`03_umbrella_windows/T{1-4}/win*/pullx.xvg`, `windows.dat`, `umbrella.mdp`
- PMF:`04_wham/T{1-4}/{pmf,histo,bsprofile}.xvg`
- dgpred 对照:`../../01-md_stimulation/analysis_common/integrated_analysis/infile/dgpred_results.csv`
- 本文件夹内自带全部生成脚本(可复现):
  - `make_report_figs.py` — Fig 1–7
  - `make_schematic.py` — Fig 0(二维双视图,MDAnalysis + matplotlib)
  - `pymol_prep.py` + `render_pymol.py` — Fig 0b(三维,PyMOL 3.1.0 卡通渲染);中间产物 `protein_T1.pdb`、`coords.txt` 也在此
  - `diagC.py`, `plan_overlap.py` — 排序漂移 / 重叠空洞诊断
- 示意图用真实 T1 平衡结构 `01_equilibration/ref/T1/step7_relax_final.gro` + `03_umbrella_windows/T1/{chain_index.ndx,windows.dat}`。
- 所有数值均从上述原始文件重新读取;两组独立核查 subagent + 两组文献检索 subagent 已交叉验证(见会话记录)。
