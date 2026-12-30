[← 模型](01-model.md) · [首页](../README.md) · 02 / 09 · [下一章　自洽方程 →](03-fields.md)

# 02　从随机游走到链段密度

这一章只解决一个问题。假设别人已经给了两张空间势能图 $w_A,w_B$，一条 AB 链的各段会出现在哪里？暂时不需要知道场从何而来。

可对照 [PSCF 的单链方程](https://pscf.readthedocs.io/en/latest/theory.html) 和 [Fredrickson 的场论教材](https://academic.oup.com/book/34783)。下面统一采用[第一章的单位](01-model.md)。

## 1　一步随机游走就能推出扩散项

以实际段数 $t\in[0,N]$ 标记链，$\Delta t$ 段的位移为 $\mathbf z$。三维理想高斯链有

$$
G(\mathbf z,\Delta t)=
\left(\frac{3}{2\pi b^2\Delta t}\right)^{3/2}
\exp\left(-\frac{3|\mathbf z|^2}{2b^2\Delta t}\right).
$$

每个分量均值为零，方差为 $b^2\Delta t/3$。定义 $q(\mathbf r,t)$ 为链从自由 A 端传播到指定位置和轮廓点时，前面这段链的构象权重。若每段的无量纲势为 $W_\alpha(\mathbf r)$，则短步递推到一阶精度给出

$$
q(\mathbf r,t+\Delta t)\simeq e^{-W_\alpha(\mathbf r)\Delta t}
\int d\mathbf z\,G(\mathbf z,\Delta t)\,q(\mathbf r-\mathbf z,t).
$$

把被积函数展开到位移二阶。奇次矩为零，二阶项给出 $\tfrac12(b^2\Delta t/3)\nabla^2 q$。再展开指数、消去 $q$、除以 $\Delta t$，得到

$$
\partial_t q=\frac{b^2}{6}\nabla_{\mathbf r}^2q-W_\alpha q.
$$

现在换元 $s=t/N$，$\mathbf x=\mathbf r/R_g$，$w_\alpha=NW_\alpha$。因 $Nb^2/(6R_g^2)=1$，修正扩散方程（modified diffusion equation, MDE）简化为

$$
\partial_s q=(\nabla_{\mathbf x}^2-w_{\alpha(s)})q,\qquad
q(\mathbf x,0)=1.
$$

其中 $0\le s<f$ 用 A 场，$f<s\le1$ 用 B 场；在接点处传播子连续。初值 1 表示自由端可以放在任一点。$s$ 沿聚合物骨架前进，方程形似扩散，含义是累积构象权重。只让密度沿一个空间方向变化时，拉普拉斯只剩一个二阶导数，原三维模型中的 $1/6$ 保持不变。

## 2　在同一个链段处接上两半

指定第 $s$ 段必须穿过 $\mathbf x$。只算 $q$ 尚未考虑余下的链是否愿意从这里出发。定义从 B 端向回算的 $q^\dagger$，仍用同一个物理索引 $s$。

$$
-\partial_s q^\dagger=(\nabla_{\mathbf x}^2-w_{\alpha(s)})q^\dagger,\qquad
q^\dagger(\mathbf x,1)=1.
$$

```text
A 自由端             接点                 B 自由端
s=0 ──────────────── f ───────●────────── 1
q     ───────────────────────→│
q†                            │←─────────
                         同一个 (x,s)
```

在给定相接点时两段高斯路径的权重相乘。让整条链的端点自由，得到

$$
Q=\langle q(\mathbf x,1)\rangle
=\langle q(\mathbf x,s)q^\dagger(\mathbf x,s)\rangle.
$$

**为什么任意切口都一样？** 对最后的平均值求 $s$ 导数，两个势场项正好抵消，只剩 $\langle q^\dagger\nabla^2q-q\nabla^2q^\dagger\rangle$。分部积分后体积分互消，周期边界使表面积分为零。这个证明直接给出了数值诊断 `cut_error`。

有的文献把反向传播子记为从 B 端走了多远的 $\tilde q(\mathbf x,u)$。此时 $u=1-s$，密度公式需写 $q(s)\tilde q(1-s)$，反向序列先 B 后 A。代码 `back[i]` 已经对齐正向索引，再倒序一次反而会错。

## 3　由切口权重恢复密度

固定 $s$ 的空间概率密度相对于均匀分布的比值为 $q q^\dagger/Q$，空间平均为 1。沿各自区间积分：

$$
\phi_A(\mathbf x)=\frac{1}{Q}\int_0^f q q^\dagger\,ds,
\qquad
\phi_B(\mathbf x)=\frac{1}{Q}\int_f^1 q q^\dagger\,ds.
$$

马上得出 $\langle\phi_A\rangle=f$ 和 $\langle\phi_B\rangle=1-f$。这个结论对任意有限试探场成立。**逐点** $\phi_A+\phi_B=1$ 仍要由下一章的压力场来保证。在调试时把这两种检查分开。

还可从配分函数推回同一结果。把所有路径的权重乘上 $\exp[-\epsilon\int_0^f h(\mathbf x(s))ds]$，求 $\epsilon=0$ 处的对数导数：

$$
\left.\frac{d\ln Q[w_A+\epsilon h,w_B]}{d\epsilon}\right|_0
=-\langle \phi_A h\rangle .
$$

这里的负号来自玻尔兹曼权重。写成方向导数能避免把体积平均中的因子 $1/V$ 丢掉。下一章将用它做变分。

## 4　两道手算与一段代码

**常数场。** 令 $f=0.4,w_A=1,w_B=-2$。前向传播子在 A 上为 $e^{-s}$，在 B 上为 $e^{-0.4+2(s-0.4)}$，所以 $Q=e^{0.8}$。所有位置等价，$\phi_A=0.4$，$\phi_B=0.6$。改变常数场可以改变 $Q$，无法改变单链上已有的 A 段数。

**单个傅里叶模。** 在一段无势区间上以 $1+\epsilon\cos(kx)$ 开始传播。代回方程得 $q=1+\epsilon e^{-k^2\Delta s}\cos(kx)$。这一结果说明空间高频模沿链衰减更快，也是 FFT 算法的基础。

在仓库根目录用 Python 试一个尚未自洽的场：

```python
import numpy as np
from examples.lamella import propagate

x = np.arange(64) * 2*np.pi/64
a, b, Q, cuts = propagate(np.cos(x), np.zeros_like(x), 3.6, 100, 0.4)
print(a.mean(), b.mean())                 # 0.4, 0.6
print(np.max(np.abs(cuts/Q - 1)))         # 接近舍入误差
print(np.max(np.abs(a+b-1)))              # 一般显著非零
```

**过关问题。** 如果初值是只允许端点出现在某个表面上的分布，哪一步需要改？先想如何改变初始条件和 $Q$ 的归一化，再看[接枝链讨论](extensions.md)。
