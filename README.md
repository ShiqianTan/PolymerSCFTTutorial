# PolymerSCFTTutorial

**高分子自洽场理论中文自学教程 · Self-Consistent Field Theory for Polymers**

为什么两种均聚物可以分成宏观两相，接在一起成为 AB 二嵌段后，却会排成有固定间距的薄层？这套教程沿着这个问题，从一条高斯链的随机游走出发，推导自洽方程，最后用 Python 计算层状结构的密度分布和自由能。

[从第 1 章开始](docs/01-model.md) · [打开计算笔记本](SCFT.ipynb) · [做 12 道练习](docs/exercises.md) · [查 23 组学习资料](docs/reading.md) · [导入 BibTeX](references.bib)

![对称二嵌段熔体中 A 和 B 的层状密度分布，以及选择周期所用的自由能曲线](figures/lamella.png)

图中 $f=0.5,\ \chi N=15$。左边是一个完整周期，左右边界相接。右边每个点都来自一次独立的自洽求解。界面过多和链拉伸过强都会付出代价，图中最低点附近的层状周期约为 $3.71R_g$。[查看原始数据](data/period.csv) · [复现这张图](docs/06-lab.md)

## 怎样开始

- **第一次接触 SCFT**　先读第 1、2 章，能解释为什么要分别从链的两端传播，再读第 3 章。微积分、概率和傅里叶级数的基础知识就够开始。
- **想先看到结果**　打开 [SCFT.ipynb](SCFT.ipynb)，已有运行结果。把初场振幅从 4 改为 0，观察同一组参数下的另一条解。
- **准备自己写代码**　从第 4 章的解析基准开始。先验证小扰动响应和常数场，再实现非线性求解。第 5、6 章逐步核对网格、残差和自由能。
- **准备读论文或用科研软件**　查看[资料导读](docs/reading.md)和[扩展体系](docs/extensions.md)。导读提供仅使用开放材料的路线，以及教材、作者稿、视频、勘误、软件手册和示例的入口。

## 四周自学计划

| 周次 | 阅读和实践 | 完成标志 |
|---|---|---|
| 1 | [01　从共混物到微相分离](docs/01-model.md) · [02　单链传播子与密度](docs/02-chain.md) | 从高斯步长推导修正扩散方程，说明 $Q$ 为何与切口无关 |
| 2 | [03　场论、变分与鞍点](docs/03-fields.md) · [04　RPA 与失稳波数](docs/04-rpa.md) | 独立推导均匀相自由能，计算 10.495 并说明适用范围 |
| 3 | [05　FFT、轮廓积分和 Anderson 混合](docs/05-numerics.md) · [06　层状相实验](docs/06-lab.md) | 复现两条解，优化周期，估算离散误差 |
| 4 | [五类扩展与原文核查](docs/extensions.md) · [练习、解答与小项目](docs/exercises.md) | 为共混物界面、聚合物刷、胶束或支化链写出模型改动，解释涨落的影响 |

## 在本地复现

建议使用 Python 3.9 或更新版本。求解只需 NumPy，重画图片还需 Matplotlib。已下载仓库时直接从创建虚拟环境开始。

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

[查看求解器](examples/lamella.py) · [查看七项测试](tests/test_scft.py) · [旋节线](data/spinodal.csv) · [层状剖面](data/profile.csv) · [分辨率检查](data/resolution.csv)

## 范围与来源

主线采用不可压缩、等统计段长、等段体积的柔性 AB 二嵌段熔体。程序限制场只沿一个方向变化，能够比较均匀和层状解。三维有序相、涨落采样及扩展体系属于后续学习内容。求解器的迭代次数没有动力学含义，找到一个自洽解也不能保证它是所有形貌中的平衡态。

推荐把 [Matsen 的高斯链模型综述](https://doi.org/10.1088/0953-8984/14/2/201)、[Leibler 的失稳理论](https://doi.org/10.1021/ma60078a047) 和 [PSCF 理论手册](https://pscf.readthedocs.io/en/latest/theory.html) 放在手边。正文标出对应来源，原文通过出版页、开放稿或作者站点访问。[导读末尾](docs/reading.md)说明检索范围与限制。[书目](references.bib)收录 19 条正式出版记录。教程与代码有 AI 辅助编写，图表由本仓库程序计算生成。
