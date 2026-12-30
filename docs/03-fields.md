[← 单链统计](02-chain.md) · [首页](../README.md) · 03 / 11 · [下一章　线性稳定性 →](04-rpa.md)

# 03　从多链统计到自洽方程

目标是能从一行自由能泛函重新推导 SCFT 的所有方程，尤其是压力场的符号。第一节说明泛函来源，第一次读可以从第二节开始。理论背景见 [Fredrickson 教材](https://academic.oup.com/book/34783)、[Matsen 综述](https://doi.org/10.1088/0953-8984/14/2/201) 与 [PSCF 热力学公式](https://pscf.readthedocs.io/en/latest/theory.html)。

## 1　为什么一个多链问题只需求一个 Q？

记线团的理想高斯路径测度为 $\mathcal D_0\mathbf r_j$，其中自由起点均匀分布。用物理空间的 Dirac 函数定义微观体积分数

$$
\hat\phi_\alpha(\mathbf r)=Nv_0\sum_{j=1}^n
\int_{s\in\alpha}ds\,\delta(\mathbf r-\mathbf r_j(s)).
$$

对空间取平均会得到对应嵌段的比例。下面是形式推导，局域接触和不可压约束理解为经过粗粒化，实际计算用有限网格。省去对同一体系各相相同的常数，

$$
Z\propto \int\prod_j\mathcal D_0\mathbf r_j\,
\delta[1-\hat\phi_A-\hat\phi_B]\,
\exp[-nX\langle\hat\phi_A\hat\phi_B\rangle],
\qquad X=\chi N .
$$

用泛函恒等式 $1=\int\mathcal D\phi_\alpha\,\delta[\phi_\alpha-\hat\phi_\alpha]$ 引入平滑密度变量。把每个约束的 delta 函数写成傅里叶积分，选择共轭变量符号，使指数里出现

$$
n\sum_\alpha\langle w_\alpha(\phi_\alpha-\hat\phi_\alpha)\rangle
-n\langle\xi(\phi_A+\phi_B-1)\rangle.
$$

例如 $n\langle w_A\hat\phi_A\rangle=\sum_j\int_0^f w_A(\mathbf r_j(s))ds$，因为 $nNv_0/V=1$。于是每条链只与同一组给定的场耦合，链积分因子化为 $Q^n$。这一步仍需对场积分。**SCFT 的近似发生在取主导鞍点时**，即忽略围绕鞍点的场涨落。傅里叶约束的共轭场原本沿复平面中的轮廓积分，下文用实的鞍点势书写方程。不能把整个泛函当作所有实变量的普通最小化问题。

## 2　把四类变分分开

以每链 $k_BT$ 计，选如下自由能参考：

$$
\mathcal F=-\ln Q+
\left\langle
X\phi_A\phi_B-w_A\phi_A-w_B\phi_B+
\xi(\phi_A+\phi_B-1)
\right\rangle .
$$

$-\ln Q$ 包含链在试探场中的自由能，减去场与密度的配对项以消除辅助场做功，再加真实接触作用与约束。变分时先把场与密度当作独立变量。

| 改变的量 | 一阶变分为零得到什么 | 用途 |
|---|---|---|
| $\phi_A$ | $w_A=X\phi_B+\xi$ | B 多的位置对 A 不利 |
| $\phi_B$ | $w_B=X\phi_A+\xi$ | A 多的位置对 B 不利 |
| $w_A,w_B$ | $\phi_\alpha=Q^{-1}\int_{s\in\alpha}q q^\dagger ds$ | [上一章的方向导数](02-chain.md) |
| $\xi$ | $\phi_A+\phi_B=1$ | 局部不可压缩 |

以 $w_A$ 为例，扰动方向为 $h$ 时，$-\ln Q$ 贡献 $\langle h\phi_A^{\rm chain}\rangle$，配对项贡献 $-\langle h\phi_A\rangle$。任意 $h$ 都必须成立，所以两种密度逐点相等。现在把第二章的两条 MDE 连同本表一起看，未知量已经闭合。

## 3　改用压力场和交换场

定义与 [Python 求解器](../examples/lamella.py) 一致的符号

$$
p=\frac{w_A+w_B}{2},\quad u=\frac{w_B-w_A}{2},
\qquad w_A=p-u,\quad w_B=p+u.
$$

令 $m=\phi_A-\phi_B$。自洽时有

$$
u=Xm/2,\qquad p=X/2+\xi.
$$

所以正 $u$ 偏爱 A。若某文献把交换场定义成 $(w_A-w_B)/2$，它的方程右边便会多一个负号。$p$ 的空间变化负责调节局部总密度，$p$ 的绝对值依赖参考零点。

**从鞍点看迭代方向。** 对 $X>0$，先施加不可压缩，再消去 $m$。因为 $X\phi_A\phi_B=X(1-m^2)/4$，且场项为 $-p+um$，对 $m$ 取驻值得 $m=2u/X$。于是

$$
\mathcal H[p,u]=-\ln Q[p-u,p+u]+X/4+
\langle u^2/X-p\rangle .
$$

利用单链响应，按空间平均定义的两个梯度为

$$
G_p=\phi_A^{\rm chain}+\phi_B^{\rm chain}-1,
\qquad
G_u=2u/X-(\phi_A^{\rm chain}-\phi_B^{\rm chain}).
$$

压力方向做上升，交换方向做下降。某处过密就提高共同势 $p$，两类段都会较少到访该处。代码直接更新 $u$ 的固定点残差 $-XG_u/2$，因此也能处理 $X=0$ 这个原始方程无奇异的极限。

![用两个传播子得到密度，再检查不可压缩性和交换场条件](../figures/guide/cycle.png)

沿箭头走一圈。即使密度之和处处为 1，若由密度反推的交换场与输入不符，仍需迭代。图中曲线来自同一个收敛的层状解。

## 4　两个绝对不能漏掉的自由能检查

### 共同平移势场

若同时给 $w_A,w_B,\xi$ 加常数 $c$，则 $q\to e^{-cs}q$、$q^\dagger\to e^{-c(1-s)}q^\dagger$、$Q\to e^{-c}Q$。密度不变。$-\ln Q$ 增加 $c$，场配对项在总平均密度为 1 时减少 $c$。净变化为零。程序通过减去 $p$ 的平均值固定这个自由度，仍保留 $u$ 的均值 $X(f-1/2)$。

### 无序均匀解 DIS

对均匀场，$\ln Q=-fw_A-(1-f)w_B$。场项完全抵消，故

$$
\mathcal F_{\rm DIS}=X f(1-f).
$$

令 $f=1/2,X=15$，$\mathcal F_{\rm DIS}=3.75$。自洽方程在此仍有均匀解，尽管它对某些波长的扰动已不稳定。因而要分三步判断结果：

1. 数值残差小，说明接近一个驻点。
2. 扰动分析判断局部稳定性。[第 4 章](04-rpa.md) 给出均匀相的判据。
3. 在相同系综和自由能参考下比较多种候选解，并分别优化其晶胞。[第 6 章](06-lab.md) 给出有限范围内的演示。

PSCF 文档中可见分子平移项含有 $-1$ 等常数。只有在单位、组成、分子数和参考一致时，才能把共同常数消去。跨软件复核时优先比较相对同一 DIS 解的差值。
