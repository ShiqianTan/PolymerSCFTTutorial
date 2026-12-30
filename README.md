# PolymerSCFTTutorial

**高分子自洽场理论中文自学教程**　[五张图入门](docs/visual-guide.md) · [软件和工具选型](docs/tools.md) · [Fortran PSCF](docs/09-pscf.md) · [PSCF++ 胶束](docs/10-pscfpp.md) · [CMC 与形貌相图](docs/11-cmc.md) · [论文导读](docs/reading.md)

## PSCF 可以用来做什么？

假设你合成了一种 AB 二嵌段共聚物，想知道它更可能形成层状、柱状、球状还是双连续网络，以及结构间距有多大。**SCFT**（Self-Consistent Field Theory）是计算这类平衡结构的理论，**PSCF**（Polymer Self-Consistent Field）是实现这类计算的软件。给出链的组成、相互作用、候选晶胞和初始场，就可以求出各组分的空间分布、晶胞尺寸和自由能。[PSCF 方法论文](https://doi.org/10.1021/acs.macromol.6b00107) · [官方功能说明](https://dmorse.github.io/pscfpp-man/about_features_page.html)

![左为一条 AB 二嵌段链，中为混合的无序熔体，右为周期交替的富 A 和富 B 层](figures/guide/diblock.png)

左图中青色 A 段和橙色 B 段连在同一条链上。中图和右图表示两种可能的平衡状态。要判断哪一种更有利，需要在相同条件下比较自由能。这里用珠链作概念示意，下文的密度曲线和自由能数值来自实际计算。

读表时先认两个量。$f_A$ 是 A 段占整条链的体积分数，下文简写为 $f$。$\chi N$ 是 A、B 相互作用参数与聚合度的乘积。在这里的模型中，它越大，A、B 分开的倾向越强。

| 想回答的问题 | PSCF 能给出什么 | 对应论文或示例 |
|---|---|---|
| 层状结构的间距是多少？ | 优化层状周期。在 $f_A=0.5$、$\chi N=15$ 时得到 $D\approx3.71R_g$，$R_g$ 是整条理想链的回转半径 | [官方层状输入](https://github.com/dmorse/pscf-examples/tree/a67286bb2a839755980552b0188553c5d4bb0d02/diblock/lam/iterate) · [Python 复算](docs/06-lab.md) |
| 球、柱、层和双 Gyroid，哪一种更稳定？ | 比较各自优化后的自由能。在本例 $f_A=0.36$、$\chi N=20$ 时，双 Gyroid 在四者中最低 | [四相实测结果](data/pscf/crosscheck.csv) · [Matsen 与 Schick 1994](https://doi.org/10.1103/PhysRevLett.72.2660) |
| 改变嵌段比例或不相容程度，结构何时改变？ | 分别跟踪各个有序解，用自由能交叉估计相界 | [相图教程](docs/08-phase-diagram.md) · [PSCF 扫描数据](data/pscf/matched.csv) · [Matsen 与 Bates 1996](https://doi.org/10.1021/ma951138i) |
| 加入选择性溶剂后，溶剂主要在哪里？ | 读取 A、B、溶剂的局部体积分数，检查溶剂富集和界面分布 | [官方溶液输入](https://github.com/dmorse/pscf-examples/tree/a67286bb2a839755980552b0188553c5d4bb0d02/solution/lam) · [浓度剖面](data/pscf/comparison.png) |
| 三嵌段能形成哪些复杂晶格？ | 用不同空间群试算交替柱、CsCl、NaCl、Fddd 等结构 | [ABC 算例](https://github.com/dmorse/pscf-examples/tree/a67286bb2a839755980552b0188553c5d4bb0d02/triblock) · [结果分析](docs/09-pscf.md) |
| 单个胶束的核和冠如何分布？ | C++ 版的一维程序可在球或柱对称条件下计算径向密度 | [球形和柱形胶束实操](docs/10-pscfpp.md) · [分段密度](data/pscfpp/profiles.png) · [浓度扫描](data/pscfpp/sweeps.png) |
| 胶束何时形成，浓度升高后哪种形貌更有利？ | 在同化学势下找过剩巨势零点，再在给定总浓度下比较优化后的球、柱、层自由能密度 | [CMC 收敛实验](docs/11-cmc.md) · [形貌图](data/cmc/phase_map.png) · [形貌比较论文](https://arxiv.org/abs/0903.4449) |

以上问题都附有实际计算结果。这里的 SCFT 迭代不对应真实时间，无法据此预测组装速度。收敛也只证明找到了一个自洽解。复现官方输入可分别查看[旧版 Fortran PSCF](docs/09-pscf.md) 与[新版 PSCF++](docs/10-pscfpp.md)。

## 怎样开始

[二维与三维](docs/07-multidimensional.md) · [相图](docs/08-phase-diagram.md) · [PSCF 环境与算例](docs/09-pscf.md) · [从第 1 章开始](docs/01-model.md) · [打开计算笔记本](SCFT.ipynb) · [做 12 道练习](docs/exercises.md) · [查 23 组学习资料](docs/reading.md) · [导入 BibTeX](references.bib)

- **第一次接触 SCFT**　从[五张图入门](docs/visual-guide.md)开始，再读第 1、2 章，能解释为什么要分别从链的两端传播，再读第 3 章。微积分、概率和傅里叶级数的基础知识就够开始。
- **想先看到结果**　打开 [SCFT.ipynb](SCFT.ipynb)，已有运行结果。把初场振幅从 4 改为 0，观察同一组参数下的另一条解。
- **准备自己写代码**　从第 4 章的解析基准开始。先验证小扰动响应和常数场，再实现非线性求解。第 5、6 章逐步核对网格、残差和自由能。
- **准备读论文或用科研软件**　查看[资料导读](docs/reading.md)和[扩展体系](docs/extensions.md)。导读提供仅使用开放材料的路线，以及教材、作者稿、视频、勘误、软件手册和示例的入口。

## 基础篇的四周自学计划

| 周次 | 阅读和实践 | 完成标志 |
|---|---|---|
| 1 | [01　从共混物到微相分离](docs/01-model.md) · [02　单链传播子与密度](docs/02-chain.md) | 从高斯步长推导修正扩散方程，说明 $Q$ 为何与切口无关 |
| 2 | [03　场论、变分与鞍点](docs/03-fields.md) · [04　RPA 与失稳波数](docs/04-rpa.md) | 独立推导均匀相自由能，计算 10.495 并说明适用范围 |
| 3 | [05　FFT、轮廓积分和 Anderson 混合](docs/05-numerics.md) · [06　层状相实验](docs/06-lab.md) | 复现两条解，优化周期，估算离散误差 |
| 4 | [五类扩展与原文核查](docs/extensions.md) · [练习、解答与小项目](docs/exercises.md) | 为共混物界面、聚合物刷、胶束或支化链写出模型改动，解释涨落的影响 |

## 一维层状相实验

![对称二嵌段熔体中 A 和 B 的层状密度分布，以及选择周期所用的自由能曲线](figures/lamella.png)

图中 $f=0.5,\ \chi N=15$。左边是一个完整周期，左右边界相接。右边每个点都来自一次独立的自洽求解。界面过多和链拉伸过强都会付出代价，图中最低点附近的层状周期约为 $3.71R_g$。[查看原始数据](data/period.csv) · [复现这张图](docs/06-lab.md)

装好下文的 Python 依赖后，运行 `python3 examples/guide.py --interactive`。把滑块从 A 端拖到 B 端，观察链段最常出现的位置如何变化。交互视图需要中文字体和图形窗口，也可直接[查看三个位置的数值对照](docs/visual-guide.md)。

## 二维、三维和相图实验

![体心立方球状相、六方柱状相、双 Gyroid 网络及对应的密度截面](figures/morphologies.png)

上排显示三种富 A 区域。两种颜色标出双 Gyroid 的两套互穿网络。下排是相同色标下的密度截面。三列的 $f$ 不同，用于认识形貌。要判断哪种相更稳定，需要像下面的第 8 章一样在相同条件下比较。

| 进阶章节 | 运行什么 | 能回答什么问题 |
|---|---|---|
| [07　二维与三维 Python 求解器](docs/07-multidimensional.md) | [多维求解](examples/scft_nd.py) · [密度与连通性](examples/morphology.py) · [三组场文件](data/fields/) | 如何选晶胞和初场，怎样确认双网络贯穿三个方向？ |
| [08　用自由能计算相图](docs/08-phase-diagram.md) | [周期优化与扫描](examples/phase_scan.py) · [二分法找相界](examples/boundary.py) · [76 点初扫](data/scan/phases.csv) · [11 点加密](data/refined/phases.csv) | 哪一相更稳定，哪些相界仍需加密？ |
| [09　Fortran PSCF 实操](docs/09-pscf.md) | [构建环境](pscf/build.sh) · [24 份官方输入的结果](data/pscf/upstream.csv) · [跨程序复核](data/pscf/crosscheck.csv) · [日志与原始场 ZIP](data/pscf/results.zip) | 如何跑通上游例子，怎样让两套软件的能量和长度可比？ |
| [10　PSCF++ 胶束与周期相](docs/10-pscfpp.md) | [CPU 构建](pscfpp/build.sh) · [18 个任务](pscfpp/run.py) · [402 个扫描点](data/pscfpp/sweeps.csv) · [跨版本对照](data/pscfpp/matched.csv) | 如何识别冠层、区分盒内浓度和均相参考浓度，怎样与旧版核对四相自由能？ |
| [11　CMC 与胶束稳定性](docs/11-cmc.md) | [零点搜索](pscfpp/cmc.py) · [胞长优化](pscfpp/phase_cells.py) · [43 组零点](data/cmc/roots.csv) · [102 点形貌图数据](data/cmc/phases.csv) | 怎样把离散误差与物理效应分开，怎样识别可能发生宏观分相的点？ |

安装下文的依赖后，可从仓库根目录执行：

```bash
python3 examples/scft_nd.py HEX --backend fft
python3 examples/scft_nd.py BCC
python3 examples/scft_nd.py G --n 32 --ns 200 --out output/G.npz
python3 examples/phase_scan.py --x 20 --f 0.36 --out output/one
python3 examples/plot_nd.py
python3 examples/explore.py
```

[交互查看器](examples/explore.py) 需要支持图形窗口的 Matplotlib 后端。它从仓库读取已收敛的密度，可切换形貌、切片、阈值和观察角度。无显示器的环境可直接使用 `plot_nd.py`，结果输出到 `output/gallery/`。图中三维视图来自计算密度，HEX 假定沿柱轴不变。

![离散相图和自由能交叉](figures/phase_map.png)

图 A 的叉号表示搜索不完整，空心外圈表示已找到的前两名每链能差小于 0.001。图 B 是 $X=\chi N=20$ 的加密扫描。以 $f=0.36$ 为例，[PSCF 和 Python 的结果](docs/09-pscf.md)都给出 G、HEX、LAM、BCC 的自由能从低到高依次排列。

## PSCF++ 实验　球形与柱形胶束

![球形胶束的中心截面、柱形胶束的轴向截面与三种链段的径向体积分数](data/pscfpp/profiles.png)

在 B 均聚物中加入 AB 二嵌段。左侧截面由径向解按对称性重建。右侧把与 A 相连的 B 嵌段（橙色）和游离的 B 均聚物（蓝色）分开，才看得清冠层。两组官方输入的平均浓度不同，不能直接用它们判断球和柱谁更稳定。

[第 10 章](docs/10-pscfpp.md)从构建、输入和迭代讲到过剩巨势、网格误差与两条浓度曲线。另用相同条件下的四种周期相[对照新旧版本](data/pscfpp/compare.png)。安装 Python 依赖后，无需编译即可从[输入与结果归档](data/pscfpp/results.zip)重新生成表格和图片。

```bash
python3 pscfpp/report.py --raw data/pscfpp/results.zip --out output/replay
python3 pscfpp/plot.py --data output/replay
```

### 胶束形成阈值和形貌相图

[第 11 章](docs/11-cmc.md)在 $f_A=0.125$、$\chi N=88.5$ 的 AB/B 模型中，按过剩巨势零点估计球形 CMC。对空间和链轮廓分别外推后，均相储库中 AB 的体积分数约为 **0.47063 vol%**。[查看收敛图](data/cmc/convergence.png) · [下载零点与代表性输入](data/cmc/checks.zip)

![球、柱、层的单胞形貌图及总浓度 70% 时的自由能比较](data/cmc/phase_map.png)

图中研究较高的盒内总浓度。每个点都分别优化了三种几何的单胞尺寸。黑圈表示存在能量更低的两态组合，虚线表示单胞交叉。如何判断共存风险，见[下凸包检验](data/cmc/hull.png)。只用已发布数据，即可从仓库根目录复算。

```bash
python3 pscfpp/cmc_report.py --out output/replay-cmc
python3 pscfpp/cmc_plot.py --out output/replay-cmc
```

## 在本地复现

建议使用 Python 3.9 或更新版本。自编 Python 求解器只需 NumPy，重画图片还需 Matplotlib。已下载仓库时直接从创建虚拟环境开始。

```bash
git clone https://github.com/ShiqianTan/PolymerSCFTTutorial.git
cd PolymerSCFTTutorial
python3 -m venv .venv
source .venv/bin/activate
python3 -m pip install -r requirements.txt
python3 examples/rpa.py
python3 examples/lamella.py --out output/lam
python3 -m unittest discover -s tests -v
```

Windows PowerShell 可用 `py -m venv .venv` 和 `.venv\Scripts\Activate.ps1`，后续将 `python3` 换为 `python`。笔记本是可选入口。在同一环境下安装 `python3 -m pip install jupyterlab` 后，从仓库根目录运行 `jupyter lab SCFT.ipynb`。

### 第一次运行，先核对三个数字

| 计算 | 本仓库的结果 | 怎样理解 |
|---|---:|---|
| [RPA](examples/rpa.py) 对称链失稳值 | $\chi N\simeq10.49487$ | 连续波数下均匀相失去局部稳定性 |
| 同一失稳点的波长 | $2\pi/k_*\simeq3.22949$ | 以整链 $R_g$ 为单位，$k_*=q_*R_g$ |
| [SCFT](examples/lamella.py) 默认盒长 $D/R_g=3.6$ | $\Delta F/(nk_BT)\simeq-0.319054$ | $\chi N=15$ 时层状解相对同参数均匀解的能差 |

试试下面的对照。第一行保留均匀解，第二行关闭加速，第三行重新生成仓库内的图和 CSV。

```bash
python3 examples/lamella.py --seed 0
python3 examples/lamella.py --depth 0
python3 examples/figures.py
```

[查看求解器](examples/lamella.py) · [查看自动化测试](tests/) · [旋节线](data/spinodal.csv) · [层状剖面](data/profile.csv) · [分辨率检查](data/resolution.csv)

## 软件、代码库与工具

[打开独立工具指南](docs/tools.md)，按研究任务查找项目、程序名、示例和适用范围。

| 任务 | 推荐起点 |
|---|---|
| 复现本教程的 24 份官方输入 | [Fortran PSCF](https://github.com/dmorse/pscf) · [配套输入](https://github.com/dmorse/pscf-examples) · [本地构建与验收](docs/09-pscf.md) |
| 新建 CPU 或 GPU 周期计算，探索复杂链架构 | [PSCF C++/CUDA](https://github.com/dmorse/pscfpp) · [polymerfts](https://github.com/yongdd/polymerfts) |
| 查看密度、检查三维网络 | [Polymer Visual](https://github.com/kdorfmanUMN/polymer_visual) · [本仓库的交互查看器](examples/explore.py) · [Gyroid 连通性计算](examples/morphology.py) |

## 范围与来源

主线采用不可压缩、等统计段长、等段体积的柔性 AB 二嵌段熔体。Python 求解器比较 DIS、LAM、HEX、BCC 和双 Gyroid，在给定候选相和晶胞限制下作图。PSCF 实验另外覆盖三嵌段、选择性溶剂与 B 均聚物介质中的胶束。这里没有执行热涨落采样。求解器的迭代次数没有动力学含义，找到一个自洽解也不能保证它是所有形貌中的平衡态。

推荐把 [Matsen 的高斯链模型综述](https://doi.org/10.1088/0953-8984/14/2/201)、[Leibler 的失稳理论](https://doi.org/10.1021/ma60078a047) 和 [PSCF 理论手册](https://pscf.readthedocs.io/en/latest/theory.html) 放在手边。正文标出对应来源，原文通过出版页、开放稿或作者站点访问。[导读末尾](docs/reading.md)说明检索范围与限制。[书目](references.bib)收录 19 条正式出版记录。教程与代码有 AI 辅助编写，[首页概念插画](figures/guide/README.md)由 imagegen 生成，数值图由本仓库程序绘制。
