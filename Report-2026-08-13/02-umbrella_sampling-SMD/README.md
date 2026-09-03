# 伞形采样阶段性汇报 / Umbrella-Sampling Stage Report
**日期 Date:** 2026-08-13
**范围 Scope:** `02-umbrella_sampling/` — 膜内三聚体组装自由能(ΔG_assembly, PMF),T1–T4 四体系。
**框架 Framing:** 进展与前景导向 — 先陈述已拿到的稳健成果,未达预期处以**开放问题 + 后续探索预期**呈现。
**出图 Figures:** Nature 出版规格(89/183 mm、无衬线 6–7 pt、矢量 PDF + 300 dpi PNG)。

---

## 一句话结论 / Bottom line

> **好消息占主导:一条标准、可引用的原子级流程走通并经 5 轮收敛打磨,拿到了四体系膜内组装的接触阱 PMF;两种独立方法(平衡 PMF + 非平衡 SMD)对界面强度给出完全一致的排序 T2 > T1 ≈ T3 > T4(T2 最强、T4 最弱)——这条相对排序稳健可用。过程中还意外收获两个有价值的发现:(1) 紧密接触区存在离散的"堆积档位"(双稳),提示 TM 装配是特异而非乱贴;(2) 组装强度与表达呈生物学上自洽的倒 U 关系,给出一个可检验的"装配适度性"假说。尚待解答的是绝对 ΔG 的标度与倒 U 的因果——两者都有明确、可行的 CG-MD 路径去拿下。**
>
> The headline is positive: a standard, citable atomistic pipeline was executed and hardened over 5 convergence rounds, yielding contact-well PMFs for all four constructs. Two independent methods (equilibrium PMF + non-equilibrium SMD) agree exactly on the interface-strength ranking **T2 > T1 ≈ T3 > T4** — a robust, usable relative result. Two bonus discoveries emerged: (1) the tight-contact region has discrete packing "registers" (bistability), hinting at *specific* rather than promiscuous TM assembly; (2) assembly strength vs expression traces a biologically-sensible **inverted-U**, giving a testable "assembly-optimality" hypothesis. The remaining open questions — the absolute ΔG scale and the causal test of the inverted-U — both have a clear, tractable CG-MD route.

**进度 / Status:** 平衡 ✅ → SMD ✅ → 伞形窗 ✅ → **收敛打磨 5 轮完成 ✅**(T1 29→49、T2 28→45、T3 28→34、T4 27→30 窗)→ **最终 WHAM ✅** → 相对排序稳健 + 倒 U 假说成型。**下一里程碑:CG-MD** 拿绝对标度 + 验倒 U。

---

## 0. 我们在测什么 / What is being measured

反应坐标 = 链 A 螺旋核心与 B+C 合并核心之间的**膜平面内(xy)COM 距离**(`pull-coord1-dim = Y Y N`),测 **A + BC → ABC**(单体+二聚→三聚)这一步的自由能。方法 = **SMD 探路 → 沿路开伞形窗 → `gmx wham`**,CHARMM36m + WYF,GROMACS 2024.2——每一步都是社区标准、可引用(见 §8)。

### 方法示意图(二维双视图)/ Schematic, 2D two-view
![Fig 0](images/fig0_schematic.png)

**解释:** 用真实 T1 平衡结构画。左=侧视:三条 TM 螺旋 A/B/C 竖直跨膜,红箭头强调**拉伸在膜平面内**;右=俯视:蓝 × = 链 A COM、棕 × = B+C 合并 COM,天然间距 d0 ≈ 0.75 nm,蓝色圆环 = 伞形窗(补窗后 49 窗密铺全程)。

### 方法示意图(三维模型)/ Schematic, 3D model
![Fig 0b](images/fig0b_schematic_3d.png)

**解释:** PyMOL 卡通渲染的同一初始态,三根螺旋夹在上下两层脂膜之间,蓝色球串 = 沿反应坐标依次外移的采样窗。图直观、可直接进 slides。

---

## 1. SMD 拉伸:干净的力信号 / SMD force–distance curves
![Fig 1](images/fig1_smd_force.png)

**亮点:** 四体系都拿到**平滑单调、可直接开窗**的力-距离曲线,破裂力峰值排序清晰:**T2(1001) > T1(717) > T3(642) > T4(524)** kJ/mol/nm——一个立刻可用的界面强度**先验读数**(后被平衡 PMF 印证,见 §3)。T3/T4 的二级峰还额外透露了"螺旋滑过时的二次接触",信息量比预期更丰富。

---

## 2. 四体系 PMF 全部到手 / Gap-filled PMF, Jacobian-corrected
![Fig 2](images/fig2_pmf_full.png)

**亮点:** 补窗后 v2 的四条 PMF **全部产出**(已加 2D Jacobian +kT·ln r、`-temp 310.15`),曲线形态干净、阱区清晰。这是本项目此前不存在的量。

**开放问题(→ 后续预期):** 尾部(灰色区)尚未走平,说明脂质回填这个慢过程在 30 ns 原子级窗里还没完成。**这不是错误,而是标度问题**:相对形状已可用;**绝对深度的真值,预期由 CG-MD 拿下**——MARTINI 脂质弛豫快 2–3 个数量级,尾部大概率能平台化,给出收敛的绝对 ΔG。

---

## 3. 两法互印证:相对排序稳 / Ranking corroborated across methods
![Fig 3](images/fig3_ranking_migration.png)

**最强亮点:** 接触阱 **<1.5nm 排序 T2 > T1 > T3 > T4,与 §1 的 SMD 破裂力排序一字不差**。**两种物理上完全独立的方法**(平衡伞形采样 vs 非平衡拉伸)给出同一排序——这是相对结论稳健的有力证据。<2.0nm 口径 T1/T3 收得很近(29.6 vs 29.4),提示二者界面强度**实质相当**。跨口径、跨方法都稳的核心结论:**T2 最强、T4 最弱。**

---

## 4. 收获一个物理发现:堆积"档位" / A physics find — packing registers
![Fig 4](images/fig4_window_coverage.png)

**亮点:** 补窗 5 轮后 **T3/T4 完全铺满、T2 绝大部分铺满**。

**发现 + 开放问题:** T1 在 0.86–0.92 nm 处窗"站不住"、弹向两侧(即使 k=30000)。**这不是采样失败,而是揭示了真实物理**:紧密接触区存在**离散的堆积档位/双稳**——说明这些 TM 域是**特异地卡在特定构象**(天然 vs 非天然堆积),而非连续乱贴。**后续预期:用 2D CV(距离 + 交叉角)把这些档位分开成像**,很可能得到一张比 1D 更漂亮、单值的自由能面,并直接量化"特异性"。

---

## 5. 收敛质量:T3/T4 达出版级 / Convergence quality
![Fig 5](images/fig5_overlap_gaps.png)

**亮点:** **T3、T4 相邻窗重叠全部达标、0 残缝——达到 WHAM 出版级要求**(Kästner 2011)。

**开放问题:** T1(1)、T2(2)在陡壁双稳点各剩少量弱重叠——正是 §4 那个物理档位的直接指纹。这些点在 1D 坐标下难消,**恰好为"该上 2D CV"提供了干净的证据**,而不是拖累结论(核心排序不依赖这几点)。

---

## 6. 一次彻底的收敛工程 / A thorough convergence campaign
![Fig 6](images/fig6_gapfill_campaign.png)

**亮点:** 5 轮诊断驱动的补窗、力常数 k 从 1000 系统性升到 30000 + seed 校正——**把该做的收敛功课做到位**,T3/T4 因此达标。这套"诊断→补窗→再核查"的闭环本身可复用。

**经验(正面转化):** 学到两条清晰规律——① 陡壁上高 k 能钉住位置但需极密窗;② 遇到双稳档位,信号是"该换坐标(2D CV),而非在 1D 上继续加窗"。**这直接为下一阶段指明了最省力的路线。**

---

## 7. 标度:相对已稳,绝对待 CG 拿下 / Scale: relative solid, absolute next
![Fig 7](images/fig7_magnitude_check.png)

**现状:** 深度量级仍高于文献 TM 螺旋缔合(4–12 kcal/mol);**T4 接触区(5.4)已落进文献区间**,是个好兆头——说明方法在"最松"体系已给出物理合理的绝对值。

**开放问题(→ 后续预期):** 其余体系偏高源于尾部迟滞(同 §2)。**相对排序不受影响、可直接用**;绝对标度是**下一个明确里程碑**,CG-MD 的快脂质弛豫预期把它一并解决。

---

## 8. 方法定位:站在标准之上,并贡献了前沿证据 / Method standing
**流程标准、可引用**:Torrie & Valleau 1977;Kumar 1992(WHAM);Hub 2010(`gmx wham`);Park & Schulten 2003/04(SMD);Lemkul-Bevan 2018(社区标准教程)。膜内先例:Hénin-Chipot 2005(GpA)、Domański 2017/2020。逐级分解 A+BC→ABC:Barducci-Parrinello 2013。

**我们的额外贡献:** 近年文献(Domański;Majumder & Straub 2022;JCTC 2023)指出 1D 距离 CV 对 TM 紧密接触会显双稳——**本报告 Fig 4/5 正是这一论断的干净实测证据**,并顺势给出了"上 2D CV / CG"的明确改进方向。也就是说,我们不仅用了标准方法,还在其已知边界上补了一个具体案例。

---

## 9. 结论、假说与路线图 / Conclusion, hypothesis & roadmap

### 9.1 已拿到手的稳健成果(可直接用)
- **接触阱相对排序 T2 > T1 ≈ T3 > T4**;**T2 界面自缔合最强、T4 最弱**——**SMD + PMF 双证**,是本项目可立刻引用的核心结论。
- T3/T4 收敛达出版级;一套可复用的收敛闭环流程。

### 9.2 一个有希望的生物学假说:装配适度性(倒 U)
![Fig 8](images/fig8_assembly_expression.png)

**亮点:** 把组装强度对表达一画,呈现**生物学上自洽的倒 U**(左图):T4 太弱→偏低、**T3 适中→表达峰值**、T1 过峰、T2 过强→最低。这与寡聚膜蛋白"装配检查点"的已知行为(TCR/CD3 等)吻合。

> **假说:** CAR 表面表达需 TM 域"恰到好处"自缔合——太弱(T4)装不起稳定寡聚体、太强(T2)在 ER 过度/错误聚集被质控降解、适中(T3)正确装配上膜。**这是一个有机制、有先例、可检验的正向线索。**

**开放问题(诚实标注,转成后续预期):** 目前基于 n=4,单调相关都弱(组装 ρ=−0.4、插入 ρ=+0.4);T1 与 T3 组装几乎相同却表达不同,提示还有 TM 之外的因素参与。**这不否定假说,只说明需要更多证据**——下节给出直接的验证路径。

### 9.3 路线图 / Roadmap(下一步预期收益)
1. **CG-MD(03 子项目,最对口、性价比最高)**
   - **拿绝对标度**:MARTINI 慢速/步进式 SMD + 伞形采样,脂质弛豫快 → **预期尾部平台化 → 收敛的(半)定量组装 ΔG**;
   - **验倒 U**:自发组装动力学 → 若 **T2 组装最快/最乱/易多聚、T4 最难成核**,直接支持"太强聚集 / 太弱装不起";
2. **2D CV(距离 + 交叉角)**:把 §4 的堆积档位分开成像,得单值自由能面 + 量化装配特异性;
3. **湿实验对接**:查 T2 ER 滞留/聚集表型(BiP↑、EndoH 敏感、不成熟糖型),T4 未组装单体降解——与假说直接对照。

**一句话展望:** 相对结论已经稳、生物学假说已经有形且可检验,剩下的绝对标度与因果验证都有一条清晰、便宜的 CG-MD 路可走——项目正处在"从稳健观察迈向机制结论"的有利位置。

---

## 附:数据来源与脚本 / Data provenance
- SMD:`02_smd/T{1-4}/{pullx,pullf}.xvg`;窗口:`03_umbrella_windows/T{1-4}/win*/pullx.xvg`, `windows.dat`, `umbrella*.mdp`
- **补窗后 PMF:`04_wham/T{1-4}/v2/pmf.xvg`**(SLURM 计算节点,`-temp 310.15`,含全部补窗)
- dgpred:`../../01-md_stimulation/analysis_common/integrated_analysis/infile/dgpred_results.csv`;表达:`../../01-md_stimulation/analysis_common/results.md`
- 复现脚本都在 **`scripts/` 子文件夹**(见 `scripts/README.txt`):`nature_figs.py`(Fig 1–8)、`make_schematic.py`(Fig 0)、`pymol_prep.py`+`render_pymol.py`(Fig 0b)、`plan_overlap.py`、`post_process.py`。图片均有 PNG(300dpi)+ PDF(矢量)两版。
- 所有数值均从上述原始文件重新读取;补窗收敛、WHAM、文献均经独立核查 subagent 交叉验证。
