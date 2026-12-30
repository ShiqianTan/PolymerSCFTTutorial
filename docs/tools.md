[首页](../README.md) · [图解入门](visual-guide.md) · [PSCF 实操](09-pscf.md) · [论文导读](reading.md)

# 高分子 SCFT 软件、代码库和分析工具

先选物理问题，再选求解器。想比较体相的层状、柱状和球状结构，通常需要周期晶胞。想计算单个球形胶束的径向密度，可以先做球对称的一维计算。两者看起来都有“球”，边界条件和自由能比较方式却不同。

**验证范围。** 本教程实际运行了自编 Python 求解器、旧版 Fortran PSCF、官方 `pscf-examples`、[新版 PSCF++ 的两个 CPU 程序](10-pscfpp.md)及本仓库的分析工具。其他项目依据作者仓库、论文或官方文档整理，未在本机逐一编译测试。表中链接分别指向项目或对应功能说明，安装前请核对所用版本和许可。

## 1　按任务选择入口

| 我想做什么 | 从哪里开始 | 第一次运行先看什么 |
|---|---|---|
| 用最少的代码理解自洽迭代 | [一维 Python](../examples/lamella.py) · [传播子滑块](../examples/guide.py) | 固定同一晶胞，比较均匀初场和余弦初场 |
| 复现本教程的 96 个 PSCF 状态 | [Fortran 构建和运行](09-pscf.md) · [原始结果](../data/pscf/results.zip) | 单点 `diblock/lam/iterate` 的胞长和自由能差 |
| 开始新的周期相研究 | [PSCF C++/CUDA](https://github.com/dmorse/pscfpp) · [随附算例](https://github.com/dmorse/pscfpp/tree/master/examples) | 先在 CPU 上核对 LAM，再决定是否需要 GPU |
| 算单个胶束、平面或曲面界面 | [PSCF 一维程序](https://dmorse.github.io/pscfpp-man/about_programs_page.html) · [球形与柱形胶束实测](10-pscfpp.md) · [CMC 求根与稳定性](11-cmc.md) · [球形积分练习](extensions.md) | 几何权重、外边界条件、参考体相 |
| 比较支化链模型或场涨落 | [polymerfts](https://github.com/yongdd/polymerfts) · [支化传播子理论](https://dmorse.github.io/pscfpp-man/scft_propagator_page.html) | 先复现确定性 SCFT，再开启采样 |
| 看三维密度或检查网络 | [交互查看器](../examples/explore.py) · [周期连通性](../examples/morphology.py) | 改变等值面阈值，检查网络是否仍贯穿三个方向 |

## 2　PSCF 的两个版本和配套工具

### 用 Fortran 版复现历史算例

- [dmorse/pscf](https://github.com/dmorse/pscf) 是本教程第 9 章使用的旧版 Fortran 求解器。上游已停止维护。配套 [dmorse/pscf-examples](https://github.com/dmorse/pscf-examples) 提供输入文件，不包含可执行程序。推荐照着 [Arora 等的论文](https://doi.org/10.1021/acs.macromol.6b00107) 阅读。
- [输入输出指南](https://pscf.readthedocs.io/en/latest/usage.html)、[参数手册](https://pscf.readthedocs.io/en/latest/param.html)和[摘要字段](https://pscf.readthedocs.io/en/latest/summary.html)分别回答“程序从哪里读”“怎样指定模型”“能量如何解释”。初学者可将这三个页面和 [LAM 的 param](https://github.com/dmorse/pscf-examples/blob/a67286bb2a839755980552b0188553c5d4bb0d02/diblock/lam/iterate/param) 并排打开。
- 本仓库的 [run.py](../pscf/run.py)、[matched.py](../pscf/matched.py)、[refine.py](../pscf/refine.py) 和 [report.py](../pscf/report.py) 依次做批量执行、对齐四种形貌、加密 G、核验与制表。`report.py` 针对本批单聚合物正则系综输入，换用多种聚合物时需改写零模检查和字段解析。

### 用 C++/CUDA 版开展新计算

[第 10 章](10-pscfpp.md)提供固定版本的[编译脚本](../pscfpp/build.sh)、[批量算例](../pscfpp/run.py)和[结果归档](../data/pscfpp/results.zip)。CPU 路线已在 Apple Silicon 上验证。

[dmorse/pscfpp](https://github.com/dmorse/pscfpp) 也是 PSCF 软件家族的一部分。本教程简称 PSCF++。它与上面的 Fortran 版本共用很多物理概念，文件和命令要按各自版本准备。

| 程序或接口 | 适用范围 | 具体入口 |
|---|---|---|
| `pscf_rpc` | CPU，多维周期晶胞，SCFT 及部分鞍点场论模拟 | [功能表](https://dmorse.github.io/pscfpp-man/about_features_page.html) · [三维 AB/B 混合体系参数](https://dmorse.github.io/pscfpp-man/user_param_example_page.html) |
| `pscf_rpg` | NVIDIA CUDA 上的周期计算 | [硬件和构建说明](https://github.com/dmorse/pscfpp#readme)。普通 Mac 可先选 CPU 路线 |
| 一维有限差分程序 | 平面、圆柱、球对称下的 SCFT | [程序说明](https://dmorse.github.io/pscfpp-man/about_programs_page.html)。[源码说明](https://github.com/dmorse/pscfpp#readme)中的程序名为 `pscf_1d` |
| `pscfpp` Python 工具 | 准备参数文件和命令文件，解析场、热力学数据和状态 | [Python 手册](https://dmorse.github.io/pscfpp-man/analysis_python_page.html) · [Sweep 容器](https://dmorse.github.io/pscfpp-man/classpscfpp_1_1output_1_1Sweep.html) |
| 扫描与延续 | 让已收敛解成为相邻参数点的初猜 | [参数扫描示例](https://dmorse.github.io/pscfpp-man/scft_sweep_page.html) · [基函数场示例](https://dmorse.github.io/pscfpp-man/user_field_basis_page.html) |

**对照版本再复制命令。** [源码 README](https://github.com/dmorse/pscfpp#readme) 的周期程序名为 `pscf_rpc` 和 `pscf_rpg`，旧版 [v1.3.3 手册](https://dmorse.github.io/pscfpp-man/about_programs_page.html)曾用 `pscf_pc` 和 `pscf_pg`。请以自己检出的版本为准。下表以源码 README 的命令为例，假定程序在 `PATH` 中，且已进入相应算例目录。两套输入文件不可混用。

| 计算任务 | 命令示意 | 运行前检查 |
|---|---|---|
| 旧版 Fortran 的层状相 | `pscf < param > log 2>&1` | 操作写在 `param` 里，备好 `in.omega` 和 `out/` |
| C++ 的三维周期相 | `pscf_rpc -d 3 -p param -c command -e` | 分开提供参数和命令文件。核对 `command` 引用的初场路径，维度与晶胞一致 |

**容易混淆的三个名字。** `pscfpp` 是 Morse 团队的 C++/CUDA 仓库。`pscf-examples` 中的 `param` 搭配旧 Fortran 版。另一个项目 [qwcsu/PSCFplus](https://github.com/qwcsu/PSCFplus) 称为 **PSCF+**，在 GPU 框架上扩展了离散链等模型。复现论文时建议记录仓库所有者、提交号和实际程序名。

## 3　其他求解器和聚合物专用库

| 项目 | 用它学什么 | 上手建议与边界 |
|---|---|---|
| [yongdd/polymerfts](https://github.com/yongdd/polymerfts) | Python 接口，C++/CUDA 内核，连续链、离散链、支化链、SCFT 和 Langevin 场论模拟 | 从 `examples/block_copolymer/scft` 的层状例子开始。CPU 可选 FFTW 或 MKL。支化计算可读 [Yong 与 Kim 2025](https://doi.org/10.1021/acs.jctc.5c00103) |
| [liuyxpp/scftpy](https://github.com/liuyxpp/scftpy) | 阅读另一种 Python SCFT 实现 | README 有一维 AB 晶胞示范。先查看旧版依赖和示例配置，再决定是否移植 |
| [mark-vis/pysfbox](https://github.com/mark-vis/pysfbox) | 以 Python/NumPy 学 Scheutjens–Fleer 格点 SCF | `tests/` 包含刷层、吸附和带电表面等输入。格点步长、配位和边界权重应重新核对 |
| [Polymer.jl](https://github.com/liuyxpp/Polymer.jl) 与 [PolymerArchitecture.jl](https://github.com/liuyxpp/PolymerArchitecture.jl) | 在 Julia 中表示链架构，识别无环支化链的等价子结构 | 从 ABA 开始画图，检查两端相同的 A 段是否能复用计算。这些库侧重模型表示 |
| [rotskoff-group/polycomp](https://github.com/rotskoff-group/polycomp) | 用复 Langevin 方法采样聚合物场 | 需要 CUDA GPU。用 `examples/` 检查环境，再检查采样收敛与统计误差 |
| [yongdd/deep-langevin-fts](https://github.com/yongdd/deep-langevin-fts) | 研究深度学习加速的 Langevin FTS | 作者提供 `examples/Gyroid` 和预训练模型。需要 CUDA，注意训练参数范围和采样偏差 |

把两个程序当作独立复核时，先对齐总链长、统计段长、链模型、系综、能量参考和晶胞定义。确定性 SCFT 的残差只描述驻点求解。随机 FTS 还要交代采样时长、相关时间和不确定度。

## 4　可视化、数值库和数据分析

| 工具 | 在 SCFT 里具体承担的工作 |
|---|---|
| [Polymer Visual](https://github.com/kdorfmanUMN/polymer_visual) · [PSCF 手册](https://dmorse.github.io/pscfpp-man/analysis_visualize_page.html) | MATLAB 读取 PSCF 周期程序的实空间格点场，画线剖面、切片和等值面。旧版 Fortran 用户另看[随附 MATLAB 脚本说明](https://pscf.readthedocs.io/en/latest/visualize.html) |
| [PyVista 的 Gyroid 示例](https://docs.pyvista.org/examples/99-advanced/gyroid.html) | 从三维标量场提取等值面。示例展示解析曲面，换用本仓库的 `G.npz` 时要取实际的 `a` 密度数组，并正确设置点序、间距和阈值 |
| [scikit-image 的 marching_cubes](https://scikit-image.org/docs/stable/api/skimage.measure.html#skimage.measure.marching_cubes) | 把三维密度转成顶点和三角面。传入 `spacing` 使几何尺度正确，导出周期胞前处理切面与拼接 |
| [SciPy 的 ndimage.label](https://docs.scipy.org/doc/scipy/reference/generated/scipy.ndimage.label.html) | 标记离散连通分量。直接标记单盒会截断跨边界结构，计算周期绕行秩请参见 [components](../examples/morphology.py) |
| [FFTW](https://www.fftw.org/) · [LAPACK](https://netlib.org/lapack/) | 前者完成周期网格上的傅里叶变换，后者提供线性代数例程。旧版 Fortran PSCF 构建时会链接它们 |
| [GNU Scientific Library](https://www.gnu.org/software/gsl/) | PSCF C++ 版本的数值依赖之一。具体依赖按[所选程序的构建说明](https://github.com/dmorse/pscfpp#readme)确定 |

### 不安装新软件，先读一次结果

在项目根目录运行以下 Python 代码。它只读取已经提交的场，不重新求解。

```python
import numpy as np
from examples.morphology import components

with np.load("data/fields/G.npz") as state:
    phi = state["a"]
    print(phi.shape, round(phi.mean(), 4))
    print("max packing error", abs(phi + state["b"] - 1).max())
    print("components", components(phi > 0.5))
```

预期形状为 `(32, 32, 32)`，平均值为 0.36。两个分量均含 5644 个网格点，绕行秩均为 3。若自己的可视化结果看起来像许多孤立小块，先核对周期边界和分量定义。

## 5　初场生成和实验比对

- [GANs_SCFT](https://github.com/kdorfmanUMN/GANs_SCFT) 提供三维密度训练数据入口、数据增强和候选场生成代码。对照[生成式相发现论文](https://doi.org/10.1073/pnas.2308698120)，把生成场作为候选初值。最终仍需自洽收敛、优化周期、辨认结构并比较自由能。
- [Automated polymer phase identification](https://github.com/UncertaintyQuantification/automated_polymer_phase_identification) 提供二嵌段样品信息、SAXS 数据和 R 分析代码。适合练习从散射曲线识别实验相。将实验峰位与计算晶胞比较前，要确定首个允许反射、单位和晶格几何。

**工具选择练习。** 给定一个三维 G 的 `out/rho` 文件，能否直接用 `reshape` 变成 32³？先看文件头。若数据按 `N_star` 列出对称基系数，需要按相应版本转换到实空间再画图。若输入已是 `rho_rgrid`，还要核对网格尺寸、列所代表的组分和存储顺序。
