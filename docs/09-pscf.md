[← 相图计算](08-phase-diagram.md) · [首页](../README.md) · 09 / 11 · [下一章　PSCF++ 胶束 →](10-pscfpp.md) · [资料导读](reading.md) · [软件与工具](tools.md)

# 09　从源码跑通 PSCF，并用它复核 Python 结果

本章对应 [dmorse/pscf-examples](https://github.com/dmorse/pscf-examples/tree/a67286bb2a839755980552b0188553c5d4bb0d02)。仓库的输入语法属于 [旧版 Fortran PSCF](https://github.com/dmorse/pscf/tree/b84e0c9b609d7550863b66657d0f481d5ecd30e5)。上游说明该版已停止维护，新项目可考虑 [PSCF++](https://github.com/dmorse/pscfpp)。这里选择 Fortran 版是为了原样运行指定的输入文件。软件与算法背景见 [Arora 等，Macromolecules 2016](https://doi.org/10.1021/acs.macromol.6b00107)。

**实测范围。** 上游全部 24 份 `param` 均运行到 `FINISH`。19 份单点算例加 5 份扫描得到 70 个状态。另做 4 条相同条件的扫描，得到 24 个状态，再用 2 个点检查 G 的网格误差。共 96 个状态，覆盖二嵌段、三嵌段和选择性溶剂。

[70 条上游结果](../data/pscf/upstream.csv) · [24 条对照结果](../data/pscf/matched.csv) · [2 条加密结果](../data/pscf/refinement.csv) · [两种程序的对照表](../data/pscf/crosscheck.csv) · [原始日志、摘要和场文件 ZIP](../data/pscf/results.zip)

![固定组成的四相自由能比较，以及选择性溶剂在层状相中的分布](../data/pscf/comparison.png)

左图以 HEX 为水平零线，右图来自另一种含溶剂体系。右图每个位置三条曲线之和应为 1。以下从构建开始，已有数据的读者可直接看第 4 节。

## 1　环境搭建

| 项目 | 本次实际使用 |
|---|---|
| 系统 | Apple Silicon，arm64，macOS 26.6.2 |
| 编译 | GNU Fortran 16.2.0，GNU Make，`-O3 -ffree-form` ，空间群模块按上游设置不加优化 |
| FFT 和线性代数 | Homebrew FFTW 3.3.11，系统 Accelerate 提供 LAPACK 和 BLAS |
| Python | Python 3 调用上游预处理器；结果分析使用 NumPy 2.0.2、Matplotlib 3.9.4 |
| Fortran 源码 | `b84e0c9b609d7550863b66657d0f481d5ecd30e5` |
| 官方输入 | `a67286bb2a839755980552b0188553c5d4bb0d02` |

在教程仓库根目录执行。先安装[首页](../README.md)列出的 Python 依赖。已有工具可跳过相应安装命令。macOS 需要命令行开发工具，使用 Homebrew 的读者可执行：

```bash
brew install gcc fftw
gfortran --version
brew --prefix fftw
bash pscf/build.sh
```

Linux 上可用发行版软件包安装 `gfortran`、`make`、`git`、`python3` 和 FFTW3、LAPACK、BLAS 开发库，例如 Debian/Ubuntu 的 `libfftw3-dev liblapack-dev libblas-dev`。再运行同一构建脚本。Linux 步骤为移植建议，本次实测平台为 macOS。

[构建脚本](../pscf/build.sh) 将两个仓库固定到表中的提交，在 `output/pscf-env/pscf/make` 下构建。使用上游 `config.mk_r` 作为 `config.mk`，通过 `LIBDIRS` 指定 FFTW 路径，显式用 `python3` 启动预处理器。无需全局安装，也无需 CUDA、MPI 或 Python 2。若 FFTW 安装在非默认位置，可设置 `FFTW_PREFIX` 为包含 `lib/` 的目录。路径建议避免空格。

```bash
export PSCF="$PWD/output/pscf-env/pscf/make/pscf"
export CASES="$PWD/output/pscf-env/pscf-examples"
otool -L "$PSCF"     # macOS；Linux 下改用 ldd
```

本机链接列表包含 `libfftw3.3.dylib`、`libLAPACK.dylib` 与 `libBLAS.dylib`。编译出现旧式 FORMAT 缺少逗号和重复链接 `-lgfortran` 的警告，程序成功链接并完成下述验算。没有修改上游物理模型或求解器源码。

## 2　跑一个层状相，再跑整套

```bash
python3 pscf/run.py "$PSCF" "$CASES" --select diblock/lam/iterate --out output/smoke
tail -12 output/smoke/diblock/lam/iterate/log
cat output/smoke/diblock/lam/iterate/out/out
```

[运行脚本](../pscf/run.py)为每个例子复制 `param`、`in.omega`，创建独立 `out/`，在复制目录执行等价于 `"$PSCF" < param > log 2>&1` 的命令。程序写入的相对路径因此不会污染上游仓库。输入变更后应选新输出目录，脚本会拒绝把新旧文件混在一起。

单点检查通过后，按顺序运行：

```bash
python3 pscf/run.py "$PSCF" "$CASES" --workers 5
python3 pscf/matched.py "$PSCF"
python3 pscf/refine.py "$PSCF"
python3 pscf/report.py
```

第一步运行全部官方输入，第二步从第一步的四个场继续扫描，第三步从第二步的 G 场加密，第四步核验并生成报告、图和压缩包。输出依次为 `output/pscf/`、`output/matched/`、`output/check-g/`、`output/pscf-report/`。若本机内存有限，可将第一步 `--workers` 改为 1。已有结果可直接阅读仓库中的 [data/pscf](../data/pscf/)。

**重跑和排错。** 在新终端要重新设置 `PSCF` 与 `CASES`。如果输出目录已存在，可给运行脚本设置新的 `--out`，并同步调整后续脚本的 `--raw`、`--matched`、`--refine` 路径。用 `--help` 可查看每个参数。只做单个示例时直接检查其 `log`、`out/out` 和场文件，完整报告脚本会检查全套结果数量。

## 3　输入与输出怎么读

以 [diblock/lam/iterate/param](https://github.com/dmorse/pscf-examples/blob/a67286bb2a839755980552b0188553c5d4bb0d02/diblock/lam/iterate/param) 为例。逐项对照 [参数手册](https://pscf.readthedocs.io/en/latest/param.html)与[输出摘要](https://pscf.readthedocs.io/en/latest/summary.html)。

![层状单点任务的输入、迭代误差及输出文件](../figures/guide/files.png)

先读中间的收敛曲线，再读右边的热力学量。图中数据取自[运行归档](../data/pscf/results.zip)的层状单点任务。

| 块或文件 | 读什么 | 这次的含义 |
|---|---|---|
| MONOMERS、CHAINS | kuhn、block_length | 两个段长均为 1，嵌段长度 0.5 和 0.5，总参考链长为 1 |
| COMPOSITION、INTERACTION | ensemble、phi_chain、chi | 正则系综、纯 AB、$\chi N=15$ |
| UNIT_CELL、BASIS | cell_param、group_name | 初始胞长约 1.38360，使用反演对称性 |
| DISCRETIZATION | ngrid、chain_step | 40 个空间点，名义轮廓步长 0.01 |
| ITERATE | domain、itr_algo、error_max | 允许晶胞调整，Newton–Raphson，容限 $10^{-8}$ |
| in.omega、out/omega | 初始和最终场 | 采用空间群适配的基函数表示，可用于延续 |
| out/rho | 组分密度的基函数系数 | 第一行常数模给平均组成，后面各行不能直接当作实空间剖面 |
| out/out | THERMO、STATISTICS | 读自由能、晶胞参数、误差、迭代次数和基函数数目 |

该例迭代 15 次，最终误差 $7.47\times10^{-10}$，胞长 1.51610931。计算得到 `f_Helmholtz` 为 2.42932536，`f_homo` 为 2.75。相减得到 −0.32067464。如何与 Python 对齐？

- 本例取 $N=1,b=1$，所以 $R_g=1/\sqrt6$，胞长除以 $R_g$ 得 3.7137，与[第 6 章](06-lab.md)吻合。
- PSCF 用每参考段的自由能。纯熔体一般要乘参考链长换成每链。本例链长已归一为 1，PSCF 的均相值 $Xf(1-f)-1$ 比本教程少常数 1。比较 `f_Helmholtz - f_homo` 可以消去这个差别。含溶剂或多种链时还需核对平移熵、分子数和系综。
- `SWEEP` 用 `0.out`、`1.out` 等编号，0 对应初始点。独立结果数为本批输入的 `s_max + 1`。不同相的相同编号未必对应相同组成。

**实际遇到的格式问题。** 自制续算输入时，若 `end_increments` 后直接接 `FINISH`，程序会在输入末尾发生 EOF。这个版本的[主循环](https://github.com/dmorse/pscf/blob/b84e0c9b609d7550863b66657d0f481d5ecd30e5/src/pscf.fp.f90)先跳过一行，再读操作名。保留操作块之间的空行后，四组续算都正常完成。不能仅凭目录里出现了编号文件就判定任务成功。

## 4　24 份官方输入分别给出了什么？

### 二嵌段的 7 份单点输入

以下能差取 `f_Helmholtz - f_homo`。上游输入的组成和作用强度有差异，比较时先对齐两列。

| 算例 | $f$ | $X$ | 空间网格 | 最终胞长，PSCF 单位 | 能差 |
|---|---:|---:|---|---:|---:|
| lam | 0.50 | 15 | 40 | 1.516109 | −0.320675 |
| hex | 0.30 | 20 | 24² | 1.690867 | −0.397779 |
| bcc | 0.25 | 20 | 10³ | 1.925500 | −0.136249 |
| gyr/1 | 0.30 | 20 | 20³ | 3.675363 | −0.387855 |
| gyr/2 | 0.30 | 20 | 24³ | 3.674316 | −0.387226 |
| gyr/3 | 0.40 | 15 | 28³ | 3.654299 | −0.213181 |
| c15_2 | 0.25 | 25 | 32³ | 6.995631 | −0.468474 |

在 $f=0.30,X=20$，HEX 比 24³ 的 G 低约 0.01055，和 Python 扫描相序一致。G 的前两个输入可比较空间分辨率，第三个输入同时改变了 $f$ 和 $X$。C15 的统计段长为 2 和 1，采用 Anderson 混合，不能与等段长 BCC 这一行直接定相。

### 二嵌段的 5 条扫描

| 分支 | 条件 $X$ | $f$ 起止 | 状态数 | 起点到终点的能差 |
|---|---:|---|---:|---|
| LAM | 约 15 | 0.50 → 0.30 | 11 | −0.320675 → −0.002450 |
| HEX | 20 | 0.40 → 0.30 | 6 | −0.794176 → −0.397779 |
| BCC | 15 | 0.39 → 0.28 | 12 | −0.161395 → −0.002443 |
| G | 15 | 0.45 → 0.31 | 15 | −0.271176 → −0.035727 |
| C15 | 25，段长比 2 | 0.25 → 0.19 | 7 | −0.468474 → −0.021729 |

其中 LAM、G 和 BCC 在约 15 的条件下有部分重叠，HEX 却在 20。直接用上游各条曲线的交叉绘制一张相图会混入不同作用强度。下一节专门对齐这一点。

### 9 个 ABC 三嵌段与 3 个溶液输入

三嵌段覆盖 LAM、HEX、BCC、交替柱、交替 Gyroid、CsCl、NaCl、G 和正交 Fddd（o70）。各组分由 [upstream.csv](../data/pscf/upstream.csv) 的 `blocks` 列给出。相互作用三角表按 AB、AC、BC 顺序为 13、35、13。许多算例的组成不同，绝对自由能不能跨组成排序。

一个可比较的例子是 G 与 o70。二者 $f_B=0.55$，A、C 比例分别为 0.175 和 0.275，另一例对调。因为 A 与 C 的段长相同、与 B 的作用相同，交换 A 和 C 并反向读链不改变该模型。两者能差分别为 −0.129571 和 −0.140398，o70 在这对计算中更低。它有三个独立胞长约 1.73985、3.44244、6.08305。未对所有竞争相作相同精度的优化，不能由此断定完整相图。

三个溶液输入的溶剂尺寸、含量和选择性不同。图 B 用的是 [solution/lam 的实空间数据](../data/pscf/solution_lam.csv)，聚合物占 0.5，链内 $f_A=0.35$。预测平均体积分数为 $(0.175,0.325,0.5)$，实测吻合，局部和偏离 1 的最大值约 $10^{-9}$。B 与溶剂的相互作用参数为 100，A 与溶剂为 30。B 层中心溶剂贫化，A 在界面两侧出现峰值。其他两个溶液输入中溶剂对 A、B 的偏好发生改变，不可复用这条解释。部分输入的初始场已达到容限，迭代次数为零，应联合检查输出误差和平均组成。

## 5　自己生成可比较的四条分支

[matched.py](../pscf/matched.py) 分别读取 LAM、HEX、BCC、G 官方扫描的第 7、2、3、9 个编号场，核对它们对应的 $f$ 均为 0.36。用各自的最终晶胞和 `omega` 作为下一次初值，将嵌段长度统一写成 0.36、0.64，设置 `max_itr=80`。HEX 从 20 降到 15，其余从 15 升到 20，每步为 1。横向比较按实际 $X$ 对齐，不能直接按编号拼接。

| $X$ | BCC | HEX | G | LAM | 最低分支 |
|---:|---:|---:|---:|---:|---|
| 15 | −0.118950 | −0.141066 | −0.139408 | −0.120876 | HEX |
| 16 | −0.192548 | −0.224832 | −0.224969 | −0.206211 | G，接近 HEX |
| 17 | −0.278973 | −0.321220 | −0.323218 | −0.305635 | G |
| 18 | −0.376382 | −0.428113 | −0.431876 | −0.416269 | G |
| 19 | −0.483251 | −0.543848 | −0.549218 | −0.536022 | G |
| 20 | −0.598303 | −0.667106 | −0.673912 | −0.663336 | G |

上表为相对 DIS 的能差，图 A 为展示小差异又减去 HEX。$X=16$ 时 G 只低约 $1.37\times10^{-4}$，应在这个点单独加密。不能因 $X=20$ 的交叉核验通过，就把 15 与 16 之间的相界精确到小数点后数位。

### 与 Python 对照并找出最大误差来源

同取 $f=0.36,X=20$，Python 采用[第 8 章加密扫描](../data/refined/phases.csv)。双方相序都是 G、HEX、LAM、BCC，按能量从低到高排列。

| 分支 | PSCF 胞长 / $R_g$ | Python 胞长 / $R_g$ | 相对 DIS 能差的绝对偏差 |
|---|---:|---:|---:|
| G | 9.52539 | 9.53162 | 0.0002794 |
| HEX | 4.42671 | 4.42851 | 0.0000515 |
| LAM | 3.97579 | 3.97675 | 0.0000503 |
| BCC | 5.55301 | 5.55349 | 0.0000471 |

误差最大的是 G。[refine.py](../pscf/refine.py) 分两步排查，保持其他参数一致。

| G 计算 | 相对 DIS 的能差 | 与 Python 40³、200 步的偏差 |
|---|---:|---:|
| PSCF 24³，步长 0.01 | −0.67391185 | 0.00027942 |
| PSCF 24³，步长 0.005 | −0.67390989 | 0.00028137 |
| PSCF 32³，步长 0.005 | −0.67421819 | 0.00002693 |

只减半轮廓步长改变约 $2\times10^{-6}$，再加密空间网格改变约 $3.08\times10^{-4}$。本例空间离散的影响更显著。两程序仍有差别，PSCF 的[传播模块](https://github.com/dmorse/pscf/blob/b84e0c9b609d7550863b66657d0f481d5ecd30e5/src/step_mod.f90)用整步和两次半步作 Richardson 外推，Python 使用二阶对称分裂。晶胞优化也分别采用应力条件和局部抛物线拟合。

## 6　验收和可追溯性

[report.py](../pscf/report.py) 检查退出码、日志末尾、预期扫描编号、两种场系数的有限性与行数、`final_error` 和 `error_max`，以及零模组成和各模密度之和。70 个官方状态中，62 个满足各自 $10^{-8}$ 的容限，8 个 C15 状态满足 $10^{-5}$ 的容限。平均组成最大误差约 $3.5\times10^{-12}$。所有上游状态中，总密度偏差系数的绝对值最大约 $4.24\times10^{-7}$；这个量不是实空间逐点最大误差。

上游 `diblock/analyze/compare.py` 是 Python 2 后处理脚本。本教程用 Python 3 读取实际摘要，避免依赖旧模块，没有执行该 Python 2 脚本。[ZIP](../data/pscf/results.zip) 中 `upstream/`、`matched/` 和 `refine/` 分别保留本次成功计算的日志、退出码及输出。原始输入和上游源码由构建脚本按固定提交取回。二进制文件依赖平台，不放入 Git。

**练习。** 从 `matched.csv` 算出 $X=16$ 的 $F_G-F_{\rm HEX}$，再对两种形貌都加密。检查结论能否维持，并比较“最大场残差”和“自由能差随网格的变化”哪个更能限制相界精度。

[下一章](10-pscfpp.md)用新版独立初场重算此处的四相对照，并用径向程序求解球形与柱形胶束。
