# proCAR trimer 分析方法 / Analysis Method

记录T1-T4四个proCAR三聚体体系的整体分析策略。这是一份方法记录文档，不是逐步操作教程；具体命令参见各脚本本身。

This document records the overall analysis strategy for the four proCAR trimer systems (T1-T4). It is a method
reference, not a step-by-step tutorial; see the individual scripts for exact commands.

## 1. 整体稳定性分析（已完成 / Already done）

对每个体系的500ns生产轨迹（`trimerN/outfile/step7_production.{tpr,xtc}`），跑 `analysis_common/script/run_stability_analysis.sh` 得到：

- 整体/分链 RMSD、Rg、每残基RMSF（分链算，不平均，用来看C3对称有没有被打破）
- 复合体SASA、复合体内分链SASA、单独每条链的SASA、包埋SASA（= 三条单独链SASA之和 − 复合体SASA）
- 每帧螺旋交叉角（`analysis_common/script/helix_crossing_angle.py`，SVD主轴拟合，去掉两端`JUNCTION_TRIM`个junction残基）

结论已经在T1-T4各自的notebook里给出，T1整体表现最稳（RMSD/Rg/包埋SASA/螺旋角都收敛到平台期）。这部分方法论没有变化。

## 2. 三聚体结合界面分析（静态判定 + 动态验证，T1-T4已全部完成）

### 2.1 界面残基判定 —— 只用静态设计模型，且只有这一份权威列表

**为什么用静态模型**：这是设计好的严格C3对称三聚体，三条链在建模阶段就已经用刚体旋转搭好了，所以"哪些残基互相贴合"这件事在建模阶段就已经确定了，不需要靠MD轨迹去"发现"。

- 数据源：每个体系建模前、膜插入前的原始装配PDB —
  `CHARRM-GUI-v2/charmm-gui-proCAR_T{n}-*/proCAR_T{n}_..._full_{nres}aa.pdb`（3条链A/B/C，只有重原子，单帧，
  已确认chA/chB/chC三条链几何完全一致，误差在小数点4-5位，验证了严格C3对称）
- 方法：`analysis_common/script/static_interface_contacts.py`，单帧、无需轨迹。对每条链的每个残基，算它到另外两条链所有重原子的最短距离，三条链取平均，再判定是否"接触"
- **接触阈值：0.40 nm (4.0 Å)** 重原子距离（从最初的0.45nm/4.5Å收紧而来 —— 0.45nm是PISA/CAPRI式的"界面footprint"通用标准，偏宽；0.40nm更贴近真实重原子范德华接触距离，符合"真正紧密接触"而非"看起来近"的判定目标）
- 输出：`CHARRM-GUI-v2/charmm-gui-proCAR_T{n}-*/analysis/static_interface_contacts.csv`，每个体系**唯一一份**`in_contact=True`残基列表 —— **不再做任何"核心/次级"二次分层**

### 2.2 MD动态验证 —— 用静态列表作为固定输入，一视同仁评估

目的：设计好的界面，在有热运动、有膜环境的真实500ns模拟里，是不是真的能维持住。

**核心原则**：静态列表里的每一个残基都同等对待，不预先挑选"重要的"子集；任何"体系整体稳不稳"的结论，都必须是对**全部**静态列表残基算出来的，而不是挑几个代表。

用 `analysis_common/script/interface_contact_dynamics.py`（复用`protein_centered.xtc`/`protein_ref.gro`/`chain_index.ndx`，不用重新跑GROMACS），对静态列表里的每个残基：

1. **接触占有率（主线指标）**：三条链**分开算，不平均**（跟本项目一直以来对RMSD/RMSF/SASA的处理方式一致 —— 平均会把"某条链单独松脱"这种不对称现象盖住），逐帧算最短重原子距离，用同样的0.40nm阈值统计**前100ns** vs **后100ns**的接触占有率。"接触丢失"判定：早期占有率>70% 且 晚期占有率<20%。
   - 为什么不用RMSD：RMSD衡量的是整体结构偏移，跟"这个残基还贴不贴着邻链"是两个不同的问题 —— 不管用哪种叠合(fit)方式（局部叠合/整链叠合/不叠合），都会把"真实分开"和"整体晃动/内部构象抖动"混在一起，答不出"接触还在不在"这个直接问题。
2. **RMSF对比（免费，复用已有数据）**：直接从已经算好的`rmsf_chA/B/C.xvg`里，把界面残基对应位置的RMSF拎出来跟非界面残基比均值 —— 验证界面残基是不是真的更"锁死"（波动更小）。
3. **界面残基局部SASA（复用现有方法，只是加残基级别的index group）**：现有SASA分析已经能算"每条链在复合体里的SASA"（`gmx sasa -surface 0 -output "5;6;7"`），本次把颗粒度细化到每个界面残基 —— 给每个界面残基建一个新的index group，同一个`gmx sasa -output`命令带上所有残基组，得到一条连续的"这个残基被邻链包住的程度"随时间变化曲线，跟二元的接触占有率互补。
4. **体系整体稳定性结论**：对全部静态列表残基取平均晚期占有率、丢失接触数/总数 —— 完全由MD数据本身决定。

### 2.3 明确不做的，以及为什么

- **局部（界面区域）RMSD**：不做。核心问题是叠合(fit)策略的歧义 —— 只在界面区域内部叠合，测的是"这块区域自己内部构象抖不抖"；用整链或整个三聚体叠合，又会把"真的分开"和"整体晃动"混在一起。这是跟"接触还在不在"完全不同的问题，容易造成混淆。
- **氢键/盐桥分析**：不做。T1的界面是Gly-zipper（甘氨酸主导），T2是小侧链+疏水堆积，T3是芳香环堆积，T4是Gly+支链疏水混合 —— 静态模型里都没有极性/带电残基参与紧密接触，没有"设计好的"极性基线可以比对。
- **分块标准误 / 自相关校正**：不做。每个体系只有1条MD轨迹（不是多次重复实验的ensemble），做自相关校正得到的"误差棒"回答的是"我对这一条轨迹的均值有多确定"，不是"换一次重复模拟结果还会不会一样"——在n=1的情况下这是虚假的精度。
- **动态接触核对表（reconciliation）**：不做。这是一个独立的问题（"静态模型有没有漏判"），混进主线问题里会重新制造静态判定和动态验证之间的混淆。

**落地位置**：脚本 `analysis_common/script/static_interface_contacts.py` + `analysis_common/script/interface_contact_dynamics.py`；原始数据回写 `CHARRM-GUI-v2/charmm-gui-proCAR_T{n}-*/analysis/static_interface_contacts.csv` + `01-md_stimulation/trimerN/analysis/interface_dynamics_*.csv`；T1-T4四个`TN_stability_analysis.ipynb`都已加入完整的界面分析章节（静态列表、接触占有率、RMSF对比、局部SASA），全部跑通验证。

## 3. 转运/插入难度补充分析（跨体系对比，已完成，加在`integrated_analysis.ipynb`里）

前面两节都是MD能直接算出来的、"装配后稳不稳"这个问题。但湿实验数据显示：T1/T2/T3产量(TMRM+%)几乎一致，问题出在装配/合成之后的转运/表面运输环节——这需要MD之外的补充方法。以下三项都是**跨体系对比**，不依赖各自MD轨迹，所以统一加进`integrated_analysis.ipynb`，不拆开塞进T1-T4各自notebook。

### 3.1 ΔG膜插入效率打分

用**ΔG Prediction Server**（dgpred.cbr.su.se，Hessa/von Heijne基于Sec61 translocon体外实验建立的生物学疏水性标度），提交每个体系的TM螺旋设计序列，预测ΔGapp（插入ER膜的表观自由能，越负越容易被translocon识别插入）。同时用"allow subsequence"选项做了稳健性检查（服务器自动搜索序列内ΔG最低的最优子窗口，不局限于我们指定的整段边界）——确认排名不随边界选择变化，是稳健结论。

数据：`integrated_analysis/infile/dgpred_results.csv`（每个体系的full-length + optimal-subsequence两个ΔG值）。

**重要修正**：文献基准显示，插入失败/勉强插入的操作性阈值是ΔGapp > +1.4 kcal/mol；我们四个体系全部在-2.1到-6.5之间，按经典标准都"应该能插入"——所以ΔG差异只能说明*相对*插入效率高低，不能证明谁"插不进去"。

### 3.2 螺旋轮极性残基聚集分析（Rer1识别模式排查）

动机：文献（Briant, Johnson & Swanton 2017, PLoS One）发现ER→Golgi质控里的Rer1回收机制，识别的是TM螺旋上"极性/带电残基聚集在同一侧面"这个几何特征。

方法：`analysis_common/script/helical_wheel_polar_clustering.py`，复用静态装配模型（跟`static_interface_contacts.py`同一个数据源），用SVD拟合螺旋轴，直接从真实3D坐标算每个残基绕轴的角度（不是假设理想的100°/残基），检查极性/带电残基是否聚集在螺旋同一侧，以及这一侧是朝向三聚体界面（安全，被邻链保护）还是朝向脂膜（Rer1识别的危险模式）。

数据：`CHARRM-GUI-v2/charmm-gui-proCAR_T{n}-*/analysis/helical_wheel.csv`（逐残基），跨体系汇总在`integrated_analysis.ipynb`里现场用circular statistics重新算。

### 3.3 AlphaFold-Multimer组装倾向（探索性，谨慎解读）

每个体系单独跑monomer/dimer/trimer三种寡聚态（`alphafold_multimer/`目录，infile/outfile/script/log/analysis结构齐全），比较ipTM，作为独立于MD/ΔG之外、纯序列层面的组装倾向性信号。

**已知局限，务必在解读时带上**：AlphaFold-Multimer在真空里预测、完全不考虑脂膜环境；这类短的人工设计TM序列MSA信息稀薄，绝对置信度不可靠。实测结果印证了这一局限——AlphaFold认为组装倾向最强的体系，恰恰是MD/ΔG/螺旋轮分析都判定"有问题"的那个（详见`results.md`），说明这个信号方向可能是被"真空环境忽略了脂膜"这个偏差带偏了，不能替代MD/ΔG的结论，只做参考。

数据：`integrated_analysis/infile/dgpred_results.csv`（ΔG）、`alphafold_multimer/analysis/iptm_summary.csv`（AlphaFold）。三项结果的对比图/表都在`integrated_analysis.ipynb`里。

## 4. 当前状态（已全部完成）

- 0.40nm阈值下的静态界面残基判定：T1-T4全部完成
- 动态验证（接触占有率 + RMSF对比 + 局部SASA）：T1-T4全部完成，已批量加进各自notebook
- ΔG插入效率、螺旋轮极性残基聚集、AlphaFold-Multimer组装倾向：三项都已完成，汇总对比加进了`integrated_analysis.ipynb`
- 尚待推进的方向见 `next-steps-plan.md`（例如疏水失配分析、已知出口/滞留基序筛查等，仍未执行）
