[← Fortran PSCF](09-pscf.md) · [首页](../README.md) · 10 / 11 · [下一章　CMC 与形貌相图 →](11-cmc.md) · [工具选型](tools.md) · [胶束模型](extensions.md)

# 10　用 PSCF++ 计算球形和柱形胶束，再与 Fortran PSCF 对照

把少量 AB 二嵌段加到 B 均聚物中。A 段聚成核心，B 段伸到外侧。**如果把所有 B 都涂成一种颜色，能看出冠层在哪里吗？** 这一章从分辨两种 B 开始，再用两条扫描追踪球形胶束，最后换到周期体系，检验新版与旧版的自由能能否对上。

![上排为球形胶束中心截面及密度，下排为柱形胶束纵截面及密度](../data/pscfpp/profiles.png)

左图由径向密度按几何对称性重建，色彩按三种局部体积分数混合。上排取过球心的平面，下排取沿柱轴的平面，标尺长 0.5。右图绿色是 A 核，橙色是与 A 相连的 B 冠，蓝色是游离 B 均聚物。图中放大了核心附近区域，计算边界在 $r=4$。虚线表示 $\phi_A=0.5$ 的位置。

[胶束结果](../data/pscfpp/micelles.csv) · [分段密度](../data/pscfpp/profiles.csv) · [402 个扫描点](../data/pscfpp/sweeps.csv) · [官方周期算例](../data/pscfpp/official.csv) · [同条件跨版本对照](../data/pscfpp/matched.csv) · [输入与输出归档](../data/pscfpp/results.zip)

**运行范围。** 本次在 Apple Silicon 上实测 [dmorse/pscfpp](https://github.com/dmorse/pscfpp/tree/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3) 的两个 CPU 程序。共 18 个任务，11 个沿用官方输入内容，7 个为本章增加。两条扫描各有初始点和 200 步，共 402 行，另有 16 个单点。重复计算、网格检查与不同算法会覆盖相同物理条件。以下把新版简称 PSCF++。未运行 CUDA 程序或场涨落采样。

## 1　先选复现方式

### 只想读结果或重画图

在教程根目录，按[首页](../README.md)安装 NumPy 和 Matplotlib。以下命令直接读取归档，重新审查收敛、守恒和自由能，输出到新目录。无需安装 PSCF++。

```bash
python3 pscfpp/report.py --raw data/pscfpp/results.zip --out output/replay
python3 pscfpp/plot.py --data output/replay
python3 -m unittest discover -s tests -p 'test_pscfpp.py' -v
```

[分析脚本](../pscfpp/report.py)生成五份 CSV，[绘图脚本](../pscfpp/plot.py)生成三张 PNG。若只想打开某个输入，解压归档查看 `sphere/param`、`sphere/command`、`sphere/in/1.w` 及同级 `log`，柱形对应 `cylinder/`。归档还保留了扫描各点的 `.stt`、`.c` 和首尾 `.w`，周期相保留最终势场及对照组密度。体积较大的中间传播子可通过重跑生成。

### 要自己跑求解器

| 用途 | 实际程序 | 空间表示 |
|---|---|---|
| 球形、轴向均匀的无限长柱形胶束 | `pscf_1d` | 有限径向区域，只求随半径变化的场。有限差分与 Crank–Nicolson 传播 |
| 周期层、六方柱、BCC 球、双 Gyroid | `pscf_rpc -d 1/2/3` | 周期晶胞、空间群、FFT 伪谱传播和可变胞长 |

在柱形胶束里，离中心轴相同距离的点等价。HEX 则有周期重复的相邻柱，同一半径上不同方向的环境可以不同。球形胶束与 BCC 球也有这样的区别。程序名随版本演变，见[版本记录](https://github.com/dmorse/pscfpp/blob/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/HISTORY)与[本版构建说明](https://github.com/dmorse/pscfpp/blob/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/README.md)。

## 2　从源码搭建 CPU 环境

| 项目 | 本次实测 |
|---|---|
| 系统与编译器 | macOS 26.6.2，arm64，Apple Clang 21.0.0，C++11，`-O3`，GNU Make |
| 源码 | `4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3`，子模块 `src/util` 为 `4d2824f1`，`src/test` 为 `9b1bcbc5` |
| 数值库 | 现有 Conda 环境中的 GSL 2.7 和 GSL CBLAS 静态库，Homebrew FFTW 3.3.11 双精度动态库 |
| Python | 3.9.6，NumPy 2.0.2，Matplotlib 3.9.4。上游编译依赖生成器也会调用 Python |

macOS 先准备 Xcode 命令行工具、Git 和 Python 3。若用 Homebrew 管理两个数值库，可按下面操作。已安装依赖可跳过安装命令。

```bash
brew install gsl fftw
export GSL_PREFIX="$(brew --prefix gsl)"
export FFTW_PREFIX="$(brew --prefix fftw)"
bash pscfpp/build.sh
```

本机已有 FFTW 和另一环境中的 GSL，实际采用下面这条路径。先激活含 GSL 的 Conda 环境。这里用 `GSL_PREFIX` 传递头文件和库的根目录，可替换为自己的安装位置。

```bash
GSL_PREFIX="$CONDA_PREFIX" JOBS=8 bash pscfpp/build.sh
otool -L output/pscfpp/bin/pscf_rpc
```

Debian/Ubuntu 可准备 `build-essential git python3 libgsl-dev libfftw3-dev`，在 `gsl-config` 可执行时直接运行 `bash pscfpp/build.sh`。动态依赖可用 `ldd` 检查。Linux 和全 Homebrew 路线为移植建议，本次验证的是上表配置。

[build.sh](../pscfpp/build.sh) 固定提交、拉取两个子模块，设置 `PYTHONPATH` 指向上游 `lib/python`，运行 `./configure`，依次构建 `make pscf_1d` 与 `make pscf_rp`。后者产生 `bin/pscf_rpc`。脚本使用 `bld/` 构建，不需要全局安装。路径尽量不含空格。换编译器或依赖时可传一个新的构建目录，再给运行脚本加 `--root 对应目录`。

**本次排错记录**

- 第一次编译在 `bin/makeDepCpp` 报 `No module named 'pscfpp'`。这个包位于上游源码树内。手工编译时先在上游根目录运行 `export PYTHONPATH="$PWD/lib/python:$PYTHONPATH"`，再执行 make。
- `configure` 没有在 PATH 找到 `gsl-config`，留下 `GSL_INC_AUTO` 和 `GSL_LIB_AUTO`。脚本接受 `GSL_PREFIX`，通过 make 变量传入 `include/` 和两份静态库。静态链接时 `otool -L` 不会列出 GSL。
- 移动源码目录后，`bld/config.mk` 里的绝对路径会过期。到上游根目录重跑 `./configure`。若找不到 `src/util` 或 `src/test`，检查 `git submodule status`，缺失时执行 `git submodule update --init --recursive`。

## 3　先跑两例，再跑整套

```bash
python3 pscfpp/run.py --cases sphere cylinder --out output/pp-demo
tail -30 output/pp-demo/sphere/log
cat output/pp-demo/cylinder/out/h
```

[run.py](../pscfpp/run.py) 为每个任务建立独立目录，把参数和命令文件统一命名为 `param`、`command`，保留 `in/` 下的相对路径。目录已存在时会停止，复跑时请给 `--out` 新路径。以下是手工跑原版输入的等价示范，先把上游目录复制到空目录，避免覆盖示例。

```bash
PP="$PWD/output/pscfpp"
mkdir output/manual-sphere output/manual-cylinder
cp -R "$PP/examples/1d/spherical/1/." output/manual-sphere/
cp -R "$PP/examples/1d/cylindrical/1/." output/manual-cylinder/
(cd output/manual-sphere && "$PP/bin/pscf_1d" -e -p param.c1_am -c command.1 > log 2>&1)
(cd output/manual-cylinder && "$PP/bin/pscf_1d" -e -p param_am -c command > log 2>&1)
```

`-e` 回显参数，`-p` 指定参数文件，`-c` 指定命令序列。先查日志中的 `Converged`、最终误差、`FINISH`，再读输出。整套运行和重画用以下命令，结果放在 `output/`，不会覆盖已发布的基准。

```bash
python3 pscfpp/run.py --out output/pp
python3 pscfpp/report.py --raw output/pp --out output/pp-report
python3 pscfpp/plot.py --data output/pp-report
```

| 任务 | 上游目录和输入 | 用途 |
|---|---|---|
| `sphere`、`sphere_nr`、`sphere_mu` | [spherical/1](https://github.com/dmorse/pscfpp/tree/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/examples/1d/spherical/1) 中的 `param.c1_am`、`param.c1_nr`、`param.g1`，均配 `command.1` | 正则系综的两种求解法与巨正则单点 |
| `cylinder`、`cylinder_nr` | [cylindrical/1](https://github.com/dmorse/pscfpp/tree/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/examples/1d/cylindrical/1) 的 `param_am`、`param_nr` 配 `command` | 固定柱形几何，比较两种求解法 |
| `sweep_phi`、`sweep_mu` | 球形目录的 `param.cs1_am` 配 `command.s1`，`param.gs` 配 `command.s2` | 改变总浓度，再从小胶束一端改变共聚物化学势 |
| `lam`、`hex`、`bcc`、`gyr` | [rpc/scf/diblock](https://github.com/dmorse/pscfpp/tree/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/examples/rpc/scf/diblock) 各自的 `param` 和 `command` | 运行原版周期相 |
| `cylinder_blocks`、`sphere_fine`、`cylinder_fine` | 本章增加分段输出，或把 401 个径向点加密到 801 个 | 识别冠层、检查空间误差 |
| `match_lam`、`match_hex`、`match_bcc`、`match_gyr` | 本章修改新版周期输入和初场 | 对齐第 9 章的旧版计算 |

## 4　逐项读懂球形与柱形输入

[球形参数原文](https://github.com/dmorse/pscfpp/blob/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/examples/1d/spherical/1/param.c1_am) · [柱形参数原文](https://github.com/dmorse/pscfpp/blob/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/examples/1d/cylindrical/1/param_am)

先看 `Mixture`。这里有两种化学单元 A 和 B，也有两类分子 AB 和 B。介质是一条有构象熵的 B 均聚物，所以有两个 `Polymer` 块。两个分子都取归一化链长 1。A 的编号为 0，B 为 1。

| 参数 | 球形 / 柱形取值 | 物理含义 |
|---|---|---|
| `nMonomer`、`monomers` | 2，1.0 和 1.0 | 化学单元种类数和统计段长 |
| 第一个 `Polymer` 的 `blocks` | `0 0.125`、`1 0.875` | 一条 AB 链内部的组成，$f_A=0.125$ |
| 第二个 `Polymer` 的 `blocks` | `1 1.000` | 全 B 均聚物 |
| 两个 `phi` | 球 0.018223、0.981777。柱 0.053718、0.946282 | 整个区域中两类分子的平均体积分数，各自加起来为 1 |
| `vMonomer`、`ds` | 0.045787、0.005 | 参考体积和目标轮廓步长。程序将嵌段区间数调成偶数，A、B 实际分别为 26、176 步，见[源码](https://github.com/dmorse/pscfpp/blob/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/src/r1/solvers/Block.cpp) |
| `Interaction/chi` | `0 1 88.5` | A–B 排斥强度，本例参考链长为 1 |
| `Domain` | `Spherical` 或 `Cylindrical`，`xMax 4`，`nx 401` | 含原点及外端点，径向间距 $4/(401-1)=0.01$ |
| `AmIterator` | `epsilon 1e-8` | 球形用默认 `relNormResid`，柱形显式指定 `maxResid`。两种误差定义不同 |

**手算一个检查值。** 球形算例全盒 A 的平均体积分数为 $0.018223\times0.125=0.002277875$。核心中心的 A 却能接近 1，因为核心在球形盒中占据的体积很小。巨正则输入改用 `mu` 指定各分子的化学势，此时平均浓度从输出读取。

### 命令按什么顺序执行

以下是[球形单点的命令](https://github.com/dmorse/pscfpp/blob/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/examples/1d/spherical/1/command.1)。

```text
READ_W  in/1.w
ITERATE
COMPARE_HOMOGENEOUS 1  out/h
WRITE_C  out/c
WRITE_W  out/w
WRITE_BLOCK_C  out/b
WRITE_Q_VERTEX  0  1 out/q
FINISH
```

1. `READ_W` 从初场文件读取网格编号、$w_A,w_B$。柱形文件名为 `in/w`。原例已给出接近目标解的场，均匀初场可能停留在均相。
2. `ITERATE` 求传播子、密度及自洽场。`COMPARE_HOMOGENEOUS 1` 使用外边界的组分分布作初猜，另求**相同化学势**下的均匀参考态。边界读数与参考态可以不同。
3. `out/c` 两行表头后是编号、总 A、总 B。`out/b` 三行表头后是编号、A 嵌段、B 嵌段、B 均聚物。将后两列相加应得到总 B。原柱形命令只输出 `c` 和 `w` 两种场及 `h` 摘要。本章给 `cylinder_blocks` 在 `FINISH` 前补上分段和接点输出，并检验两次 `out/c` 完全一致。
4. `out/w` 可用于下一次迭代。`out/q` 给出第 0 条聚合物、第 1 个顶点处的两侧传播子及乘积，对应 AB 接点。它的归一化与局部体积分数不同。[回顾传播子](02-chain.md)。

## 5　先算几何平均，再量核心

球对称与柱对称共用径向形式。用 $d=3$ 表示球，$d=2$ 表示沿轴均匀的柱。以本章的归一化链轮廓为例，

$$
\partial_s q=\frac{b_\alpha^2}{6}\frac{1}{r^{d-1}}
\partial_r(r^{d-1}\partial_r q)-w_\alpha q,\qquad
\langle u\rangle=\frac{\int_0^R u(r)r^{d-1}dr}{\int_0^R r^{d-1}dr}.
$$

球壳随 $r^2$ 增重，柱壳随 $r$ 增重。中心满足正则对称条件，外边界采用零通量条件。中心处避免直接除以 $r$，见[径向离散实现](https://github.com/dmorse/pscfpp/blob/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/src/r1/solvers/Block.cpp)。本版 [Domain::spatialAverage](https://github.com/dmorse/pscfpp/blob/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/src/r1/field/Domain.cpp) 在无空腔的等距网格上，对内部点取 $i^{d-1}$，最后一点取半权，原点权重分别为球的 $1/24$ 和柱的 $1/8$，最后除以权重总和。

下面用已发布的 [profiles.csv](../data/pscfpp/profiles.csv) 重算球形平均值及核半径。采用从中心向外第一次穿过 $\phi_A=0.5$ 的位置，做两点线性插值。这是一个可重复测量的核心尺度，不能直接当作水动力半径。

```python
import numpy as np

r, a = np.loadtxt("data/pscfpp/profiles.csv", skiprows=1, delimiter=",",
                  usecols=(1, 2), max_rows=401, unpack=True)
w = np.arange(len(r), dtype=float)**2
w[0] = 1/24
w[-1] *= .5
i, = np.flatnonzero((a[:-1] >= .5) & (a[1:] < .5))
radius = r[i] + (r[i+1]-r[i])*(a[i]-.5)/(a[i]-a[i+1])
print(np.average(a, weights=w), radius)  # 0.002277875, 0.476418
```

| 指标 | 球形 AM | 柱形 AM |
|---|---:|---:|
| 日志末次迭代编号，从 0 计 | 28 | 22 |
| 日志最终误差 | 8.405×10⁻⁹ | 8.419×10⁻⁹ |
| 最大局部填充误差 $\max_r\lvert\phi_A+\phi_B-1\rvert$ | 3.51×10⁻⁸ | 9.53×10⁻¹¹ |
| 加权平均 A | 0.002277875 | 0.006714750 |
| 中心 A | 0.999175 | 0.997275 |
| $R_{1/2}$，程序长度单位 | 0.476418 | 0.308814 |
| B 嵌段峰位置及峰高 | 0.57，0.733 | 0.42，0.826 |

**读图结论。** 两种解在核心中几乎都是 A。越过核心边缘后，连接 A 的 B 嵌段出现明显峰值，外侧逐渐由游离 B 链占据。总 B 曲线接近 $1-\phi_A$，会掩盖这次交接。两组输入的平均组成不同，上表的半径差不能全归因于曲率。换算为纳米还需实际链长和统计段长标定。

**再换一种算法。** Newton–Raphson 在两例中都从编号 0 走到 1，最终误差分别为 $3.04\times10^{-11}$ 和 $4.22\times10^{-12}$，核半径与 Anderson 混合之差均小于 $2\times10^{-9}$。日志里有 `Computing jacobian`。构造雅可比的成本、已接近收敛的初场和不同容限都会影响比较，不能用编号推算加速比。球形巨正则单点 `sphere_mu` 得到 $\bar\phi_{AB}=0.018223055$ 和 $R_{1/2}=0.476418$，也回到附近的解。

## 6　从 out/h 读过剩量与 CMC

[HomogeneousComparison.cpp](https://github.com/dmorse/pscfpp/blob/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/src/r1/system/HomogeneousComparison.cpp) 给出参考态和符号约定。记 $v$ 为 `vMonomer`，体积 $V$ 在球形取 $4\pi R^3/3$，柱形按单位轴长取 $\pi R^2$。令 $M=V/v$。程序里的 `f`、`p` 以每参考体积的热能为单位。

$$
\frac{\Delta\Omega}{k_BT}=-(p-p_{\rm hom})M,\qquad
\frac{\Delta F}{k_BT}=(f-f_{\rm hom})M,\qquad
\frac{\Delta V_{AB}}{v}=(\bar\phi_{AB}-\phi_{AB,\rm hom})M.
$$

| `out/h` 字段 | 球形 | 柱形，积分量按单位轴长 |
|---|---:|---:|
| `V(tot)/v` | 5854.9932 | 1097.8112 |
| 第 0 种分子的 `phi(homo)` | 0.004982815 | 0.005471879 |
| 第 0 种分子的 `deltaV` | 77.5212 | 52.9651 |
| `delta p` | −3.2353×10⁻⁸ | +6.1377×10⁻⁷ |
| `Phi (ex)`，过剩巨势 | +0.0001894 | −0.0006738 |
| `F (ex)`，过剩 Helmholtz 自由能 | 445.899 | 309.566 |

以球形为例，$(0.018223-0.004982815)\times5854.9932\approx77.52$。本例 AB 链长为 1，因而也可读作相对参考态多出的 AB 链数。换链长时还要除以每条链所占的参考体积数。柱形的 52.97 对应单位轴长上的过量。两个结果没有共同的总量基准。

[上游球形说明](https://github.com/dmorse/pscfpp/blob/4d65c6f41b4f7d80da5c83001ddc2422ad76b7b3/examples/1d/spherical/1/CONTENTS)采用过剩巨势为零的 SCFT 判据讨论临界胶束浓度（CMC）。在此判据下，球形单点接近零，对应均相参考浓度约 **0.4983 vol%**。盒内总量 1.8223 vol% 包括胶束中的链。用 `F (ex)` 判断相同化学势下的零点会混入两态分子数不同的影响。

### 为什么暂时只说“接近”？

固定 $R=4$、$ds=0.005$、组成、相互作用和解法，将初场沿半径线性插值到 801 点，重新求解。下表把空间离散误差与迭代误差分开。

| 几何 | 401 点核半径 | 801 点核半径 | 401 点过剩巨势 | 801 点过剩巨势 |
|---|---:|---:|---:|---:|
| 球 | 0.476418 | 0.476387 | +0.000189 | +0.038775 |
| 柱 | 0.308814 | 0.308817 | −0.000674 | +0.046904 |

核半径的绝对变化小于 $3.1\times10^{-5}$，柱形过剩巨势却换了符号。两个接近的压力相减，再乘以约 $10^3$ 至 $10^4$ 的因子，会放大误差。求精确 CMC 应逐一减小 $ds$、扩大外边界、加密径向网格，在每组精度下重新找到包围零点的两个状态并求根。[第 11 章](11-cmc.md)实际完成了这些收敛检查，球形储库阈值从原始网格的 0.49828 vol% 修正到约 0.47063 vol%。要比较球与柱的稳定性，还需相同的储库条件、统一的热力学归一化和聚集体模型。可对照[有限胞与平移熵讨论](extensions.md)。

## 7　两条球形扫描如何接起来

![组成和化学势扫描中的核心半径、折返点及过剩巨势](../data/pscfpp/sweeps.png)

1. **绿色，固定每一步的组成。** `param.cs1_am` 设置 `ns 200`。从 `in/1.w` 出发，AB 的 `phi_polymer 0` 总改变量为 −0.01222，B 均聚物等量增加。第 $k$ 点的 AB 浓度是 $0.018223-0.01222k/200$。输出 `csl/0.stt` 到 `csl/200.stt`。由右上向左下读左图，核心从 0.47642 收缩到 0.25475。
2. **橙色，固定每一步的化学势。** `param.gs` 配 `command.s2`，从上游已提供的 `in/2.w` 开始。$\mu_{AB}=5.60908591992+0.4k/200$，$\mu_B=-0.0036515433392$。第一个点的过量 AB 为 9.79385，与上一段末点 9.79380 接近。两段分别求解，未强制把末点复制成首点。
3. **看中间的局部放大。** 沿橙线从上往下，最小总浓度出现在采样点 31，约 0.59626 vol%。之后总浓度回升到 0.67213 vol%，核心半径却继续缩到 0.20199。利用上一节公式拆开看，均相参考浓度上升，胶束过量继续从 7.92 降到 1.39。有限盒中同一总浓度附近可以出现大小不同的胶束解。
4. **看右图。** 横轴是相对均相多出的 AB 体积，以 $v$ 为单位。绿色第 164 步的过剩巨势在采样点中最高，约 $19.35\,k_BT$。沿曲线化学势也在变化，这个峰不能解释为固定储库下的成核势垒。中图的最低浓度也不是 CMC 判据。

[扫描数据](../data/pscfpp/sweeps.csv)中 `step` 从 0 开始。两套 `log` 都先做一次 `ITERATE`，再做 `SWEEP` 的 201 个状态。表里只收录扫描。检查 `.stt` 中的实际组成和化学势，`csl/log` 的第二列是进度 $k/200$。本次扫描最大局部填充误差约 $1.34\times10^{-6}$，与日志中相对范数的阈值 $10^{-7}$ 要分别理解。

## 8　用四个周期相对照 Fortran PSCF

[旧版手册](https://pscf.readthedocs.io/en/latest/intro.html)针对周期结构。第 9 章的旧版无法直接运行本章的一维径向命令。选取两个版本都支持的周期相，先看[官方原始结果](../data/pscfpp/official.csv)。

| 官方任务 | $f_A$ | $\chi N$ | 网格 | 优化胞长 | 相对均相自由能 |
|---|---:|---:|---|---:|---:|
| LAM | 0.56 | 12 | 40 | 1.383595 | −0.031125 |
| HEX | 0.30 | 20 | 24² | 1.690867 | −0.397779 |
| BCC | 0.25 | 20 | 32³ | 1.923200 | −0.135411 |
| G | 0.35 | 15 | 32³ | 3.509536 | −0.118575 |

**不能把上表四行拿来排名。** 每一行用的是自己的物理参数。以 G 为例，在 `output/pp/gyr` 下的等效调用为 `pscf_rpc -d 3 -e -p param -c command`。`mesh` 指空间网格，`lattice cubic` 约束晶胞，`groupName I_a_-3_d` 选择空间群，`isFlexible 1` 允许胞长变化。`READ_W_BASIS` 读取包含初始胞长的对称基场，`ITERATE` 求解，`WRITE_C_RGRID` 导出实空间组分密度。

### 重新对齐参数

[第 9 章的 Fortran 表](../data/pscf/matched.csv)固定 $f_A=0.36$，取 HEX 的第 0 步及其他相第 5 步，名义 $\chi N=20$，部分扫描点实际记录为 19.999999978。新版按各相对应网格、相同链模型、等段长、$ds=0.01$ 和可变胞长重新求解。取各自 **C++ 原例** `in/w.bf` 的常数项和前五个低频基函数作为初场，更新 `N_basis`，从头迭代。未使用旧版最终场作初猜。

两个程序都按本例参考链长 1 取均相自由能 $F_{\rm DIS}/k_BT=\chi N f(1-f)-1$，新版为 3.608。新版读 `fHelmholtz`，旧版读 `f_Helmholtz`，各自减去均相值。表中能量为每链 $k_BT$，胞长 $a$ 用程序原始单位。转换成 $a/R_g$ 时乘以 $\sqrt{6}$。

![在相同物理条件下叠合两版的能量，并放大每链自由能差](../data/pscfpp/compare.png)

| 相 | 网格 | 旧版 $\Delta F$ | 新版 $\Delta F$ | 绝对差 | 新版 $a$ |
|---|---|---:|---:|---:|---:|
| G | 24³ | −0.67391185 | −0.67391200 | 1.51×10⁻⁷ | 3.888726 |
| HEX | 24² | −0.66710569 | −0.66710587 | 1.79×10⁻⁷ | 1.807198 |
| LAM | 32 | −0.66333555 | −0.66333547 | 8.66×10⁻⁸ | 1.623110 |
| BCC | 20³ | −0.59830322 | −0.59830316 | 6.06×10⁻⁸ | 2.267006 |

[逐项对照](../data/pscfpp/matched.csv)中最大胞长绝对差为 $1.64\times10^{-8}$。两套程序都给出 G、HEX、LAM、BCC 从低到高的顺序。G 比 HEX 低约 $0.006806\,k_BT$ 每链，比本次跨版本差异大得多。两版共享类似的离散方式，数值吻合不能代替网格收敛检查，也不能排除候选集合外的形貌。

### 迁移旧输入时逐项检查

| 项目 | 第 9 章 Fortran | 本章 C++ |
|---|---|---|
| 启动 | `pscf < param > log` | `pscf_1d -p param -c command` 或 `pscf_rpc -d 3 -p param -c command` |
| 模型与操作 | `MONOMERS`、`CHAINS`、`ITERATE` 等同一份文件 | `System{...}` 与命令文件分开，组分编号从 0 开始 |
| 初场 | `in.omega`，注意 `N_star` 与空间群名称 | 周期例 `in/w.bf` 使用 `N_basis`，径向例 `in/w` 或 `in/1.w` 为网格值 |
| 热力学 | `out/out` 中的 `f_Helmholtz`、`f_homo`、`final_error` | `log` 的 `fHelmholtz`、`cellParams`、误差，径向比较另读 `out/h` |
| 密度 | `out/rho` 常为对称基系数 | 按命令选择 `WRITE_C_BASIS`、`WRITE_C_RGRID` 或径向 `WRITE_C`、`WRITE_BLOCK_C` |

**自测。** 去掉 `WRITE_BLOCK_C` 后能否从 `out/c` 唯一分出两种 B？如果只保留球形计算的总浓度和核半径，能否逆推出均相参考浓度？第一问缺少分子身份，第二问缺少储库信息或完整分布。分别检查 `out/b` 与 `out/h`。

进一步阅读可从 [Arora 等的 Fortran 方法论文](https://doi.org/10.1021/acs.macromol.6b00107)、[Cheong 等的新版周期算法与 GPU 论文](https://doi.org/10.1140/epje/i2020-11938-y)及[均聚物介质中的胶束研究](https://arxiv.org/abs/0901.1613)开始。计算输入与本章数字的直接来源是上述固定提交的官方算例和本仓库的运行归档。
