# 下一步分析方案 / Next-Steps Plan

真正还没做的部分。已完成的（ΔG打分、螺旋轮极性残基分析、AlphaFold-Multimer组装倾向）已经归档进`analysis-method.md`（方法）和`results.md`（结果），这里不再重复。

## 待确认

- **确认proCAR设计是否来自Chen et al. 2022, *eLife*，"De novo-designed transmembrane domains tune engineered receptor functions"** ([elifesciences.org/articles/75660](https://elifesciences.org/articles/75660))。这篇论文做的正是"从头设计跨膜结构域调控受体功能"，但用的是dsTβL scale（Elazar/Fleishman实验室，已整合进Rosetta Membrane），不是ΔG预测服务器。如果proCAR的设计思路确实来自这篇论文，dsTβL可能比dgpred更贴合原始设计逻辑，值得补充跑一遍交叉验证。

## 第一优先级（便宜、直接、复用已有数据）

1. **疏水失配分析**：用OPM/PPM数据库（[opm.phar.umich.edu/ppm_server3](https://opm.phar.umich.edu/ppm_server3)，可脚本化批量提交）查ER/Golgi/质膜的经验疏水厚度参考值（文献：Mitra et al. 2004 PNAS，X光测得ER→Golgi→PM膜厚约3.7→4.2nm递增；Sharpe/Stevens/Munro 2010 *Cell*，证明TMD长度本身能决定蛋白定位在哪个细胞器）。拿T1-T4各自的疏水核心长度（可以直接用MD轨迹里实测的膜厚，已有数据）去对这个参考区间，看长度是否匹配ER还是更厚的膜——不匹配可能是被ER滞留的独立机制，不需要蛋白"坏了"。
2. **筛查已知的出口/滞留基序**：文献里有个非常贴近的先例——CD4-CAR用CD8α TM domain时完全没有表面表达，直到在TM末端加上一个**LYC基序**才恢复（TTA/TTC突变则失活）；CD28的TM domain有个**YxxxxT**异源二聚化基序，破坏它会让表面表达大幅下降。建议直接查一下T1-T4（尤其是junction区域和跨膜结构域两端）有没有类似的已知出口信号/滞留信号，这是纯序列层面的检查，不需要跑任何新工具。

## 第二优先级（需要跑网页工具，但都可行）

3. **TMDOCK/PREDDIMER/CATM 两两对接预测**（都只支持成对，不支持三聚体，需要每个体系做3对两两组合，4个体系共12次）——独立于MD、纯序列/结构对接的方式预测螺旋间packing，用来交叉验证我们MD算出来的界面残基列表对不对。TMDOCK（现搬到 [membranome.org/tmdock](https://membranome.org/tmdock)）输出最丰富，有定量的ΔGstb和界面残基，最适合直接比对。
4. **TOPCONS拓扑预测+可靠度评分**（[topcons.net](https://topcons.net)，支持批量提交）——每个残基给一个0-100的可靠度打分，用来排查是不是有哪个体系的拓扑本身就模糊（比如N/C端朝向不确定），这是比"能不能插入"更基础的一层检查。

## 不建议做的

- **TANGO / AGGRESCAN聚集倾向预测**：这两个工具是给可溶蛋白的β聚集倾向标定的，用在高疏水性的TM序列上会系统性地误判——甚至最新的AggreProt工具本身都会先跑TMHMM把TM区域过滤掉再做聚集预测，说明这个方向本身就不适用，不用花时间跑。
- **DeepTMHMM**：对我们这种"已经确定是TM螺旋"的短序列，跟TOPCONS/Phobius比没有实质性增量信息，可以跳过。
