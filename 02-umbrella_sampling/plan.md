# 伞形采样(Umbrella Sampling) 计算膜内三聚体组装自由能 — 现状与计划

## 背景 / 现在的问题

proCAR项目在研究：设计的C3对称跨膜三聚体(T1-T4四个变体)表达量低，原因是折叠/组装失败，还是别的环节。已经做完的工作（都在`analysis_common/`里）：

1. **整体稳定性 + 界面分析**（`trimer1-4/`各自notebook）：已装配好的三聚体在500ns MD里稳不稳、哪些残基构成界面——结论是T1/T2/T3装配后packing都还行，T4最弱。
2. **ΔG膜插入效率**（`integrated_analysis.ipynb`，dgpred.cbr.su.se）：T2插入translocon这一步效率最差。
3**湿实验数据**：T1/T2/T3蛋白产量(TMRM+%)几乎一致，说明问题不在翻译/生产环节；T2表面运输断崖式最差，T4也偏低。

**缺口**：以上分析测的都是"已经装配好的三聚体稳不稳"或者"单条链插入膜的难易程度"，唯独没有测过**"三条已经各自插入膜的螺旋，从分开的状态，自己组装到一起有多难"**——这是一个真实的生物学步骤（单次跨膜蛋白是先各自共翻译插入ER膜，再在膜平面内二维扩散找到彼此、组装成寡聚体，不是先在胞质里组装好整体再插入），但MD至今没有直接测过这个组装过程本身的能量学。

## 方法：伞形采样 + PMF

用GROMACS自带的pull code + `gmx wham`（不需要装任何新软件，复用项目一直在用的`gromacs/2024.2_CUDA12.4`），沿着"链间距离"这个反应坐标，算出三聚体组装的自由能曲线(PMF)：

1. **反应坐标**：链A的质心 到 链B+C质心 的距离，沿**膜平面内**方向拉开（不是垂直膜方向——真实的组装机制是膜内二维扩散，垂直方向没有意义）。
2. **生成初始路径**：从已经平衡好的三聚体（`step7_production.gro`）出发，用steered MD (SMD)把链A沿反应坐标慢慢拉开，生成一串由近到远的构型，覆盖"贴在一起"到"完全分开"（比如拉到链间距离比原始值大5-6nm）。
3. **伞形采样窗口**：在反应坐标上选15-25个窗口(具体数量/间距由实施者根据SMD路径的实际跨度决定)，每个窗口对链A加一个谐振子势(harmonic restraint)，把系统限制在目标距离附近，单独跑一段MD(建议20-50ns/窗口，需检查收敛)。
4. **WHAM合并**：用`gmx wham`把所有窗口的直方图拼成一条PMF曲线，注意检查相邻窗口的直方图有没有重叠（这是WHAM能不能算对的关键）。
5. **读数**：PMF曲线的阱深 = ΔG_assembly（组装比完全分开稳多少），曲线上如果有能垒，说明组装过程中有中间卡壳的构象。
6. **四个体系都要跑**，最后跟`integrated_analysis/infile/dgpred_results.csv`里的ΔG_insertion放在一起比较——"插入难还是组装难"哪个更能解释湿实验的表达量差异。

## 现在的目录结构（已搭好）

```
umbrella_sampling/
  infile/
    T1/ T2/ T3/ T4/    每个体系一份(全部是软链接，指向原始文件，没有复制大文件):
      topol.top          拓扑文件
      toppar/            力场参数(CHARMM36m，跟trimerN/infile/toppar是同一份，软链接不占空间)
      index.ndx          原始index分组
      chain_index.ndx     链A/B/C的atom-index分组(来自trimerN/analysis/，run_stability_analysis.sh生成的)
      step7_production.gro/.tpr   500ns生产轨迹最后一帧，作为伞形采样的起始结构
  outfile/    (空，存放SMD路径 + 每个窗口的模拟输出)
  script/     (空，存放mdp模板、pull code配置、SLURM提交脚本)
  log/        (空，SLURM stdout/stderr)
  analysis/   (空，存放WHAM输出的PMF曲线、汇总对比)
```

## 交给实施者的具体待办

1. 确认`chain_index.ndx`里chA/chB/chC分组能不能直接喂给`gmx pull`（这个index文件是`run_stability_analysis.sh`用`gmx make_ndx`基于原子编号切出来的，chA=组5/chB=组6/chC=组7，参见`analysis_common/script/run_stability_analysis.sh`里的写法）。
2. 写pull/SMD的mdp配置（`pull-coord1-groups`设成chA vs chB+chC的质心距离，`pull-coord1-rate`设一个SMD拉伸速率）。
3. 决定窗口数量、间距、每个窗口的模拟时长，需要先跑一次SMD看实际路径跨度再定。
4. 每个窗口结束后，检查直方图重叠情况(可以用`gmx wham`自带的histogram输出诊断)，不重叠的地方要加密窗口。
5. 四个体系(T1-T4)重复以上流程，PMF结果汇总到`analysis/`，最后跟ΔG_insertion结果放一起比较，可以考虑加进`integrated_analysis.ipynb`（复用现有的PALETTE/绘图风格）。

## 参考

- 项目CLAUDE.md、`analysis_common/analysis-method.md`、`analysis_common/results.md`——已完成分析的完整方法记录和结论
- `analysis_common/next-steps-plan.md`——其他仍待办的补充分析方向（跟这个伞形采样是并行、不冲突的）
