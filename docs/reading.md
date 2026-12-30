# SCFT 资料导读

[返回教程](../README.md) · [图解入门](visual-guide.md) · [软件与工具](tools.md) · [下载 BibTeX 书目](../references.bib)

第一次读 SCFT 时，先把一条链放进给定势场，再问谁产生了这个势场。读到相图时再加一个问题，作者排除了哪些其他结构？下列 23 组材料按这三步和后续专题编排。**只读开放材料**也能完成第一轮，依次选 01 → 02 → 04 → 06 → 11 → 15 → 17。编号是阅读顺序，引用时请用书目中的原文。

- **开放**表示有公开讲义、作者稿、预印本或软件文档。预印本的章节、标题和公式编号可能与期刊版不同。
- **出版页**提供书目信息，全文可能需要图书馆权限。视频标注依据作者给出的时间轴。
- 建议边读边记四列，分别写出链轮廓取值范围、长度单位、场里是否吸收了 $N$、自由能按链还是按体积计。许多看似不同的公式可以据此互相换算。

## 一、先建立直觉，再自己推一次

**01 · 从粒子切换到场｜开放视频**

Polymer Theory 的 [Simulating Polymers: From Particles to Fields (More Math)](https://www.youtube.com/watch?v=oPBkQ5FV-IU) 从 6:10 开始介绍场论推导，22:39 转入 SCFT。暂停在引入场变量的地方，写下哪一步只是改写配分函数，哪一步才丢掉涨落。数学细节用 03 或 05 核对。

**02 · 共混物、共聚物和 RPA｜开放书章**

Schmid, F. (2011). [Theory and simulation of multiphase polymer systems](https://doi.org/10.1002/9781119972020.ch3). *Handbook of Multiphase Polymer Systems*, 31–80. [作者稿](https://arxiv.org/abs/1001.1265)

先翻作者稿第 15–17 页，从二元共混物的泛函认出链熵和相互作用项。再读 III.3.1，找出对均相展开时保留的最高阶，解释为什么随机相近似（RPA）能预言初始失稳，却不能给出任意强分离下的密度轮廓。

**03 · 从单链统计走到多链场论｜出版页**

Fredrickson, G. (2005). [The equilibrium theory of inhomogeneous polymers](https://doi.org/10.1093/acprof:oso/9780198567295.001.0001). Oxford University Press. [出版社目录](https://academic.oup.com/book/34783)

先读外场中的单链，再读 [Models of many-chain systems](https://academic.oup.com/book/34783/chapter/297498459)，最后看鞍点和数值方法。在纸上做一次常数场平移，分别记录单链配分函数和归一化密度如何变。年份按牛津大学出版社页面。

**04 · 面对不同模型时如何辨认共同结构｜开放综述**

Schmid, F. (1998). [Self-consistent-field theories for complex fluids](https://doi.org/10.1088/0953-8984/10/37/002). *Journal of Physics: Condensed Matter, 10*, 8105–8138. [作者稿](https://arxiv.org/abs/cond-mat/9806277)

对照界面和表面问题，为每个模型标出分子自由度、相互作用近似和待求平均量。用这三项辨别一个模型是否还允许复用线性高斯链的传播方程。

**05 · 统一符号和近似｜出版页**

Matsen, M. W. (2002). [The standard Gaussian model for block copolymer melts](https://doi.org/10.1088/0953-8984/14/2/201). *Journal of Physics: Condensed Matter, 14*, R21–R47.

建议把这篇当作精读主线。先列模型假设，再分别写出改变嵌段比例和改变不相容强度时保持不变的量。末尾有关涨落的讨论可与 16–18 对读。

**06 · 对照公式的小抄｜开放手册**

PSCF 的 [Modified diffusion equations](https://dmorse.github.io/pscfpp-man/scft_propagator_page.html) 以链段数为轮廓坐标。把 $s$ 从 $[0,N]$ 换到 $[0,1]$，再将坐标除以 $R_g$。检查扩散系数和势项是否一起改变。重点看沿轮廓不变的正反传播子乘积积分，适合用作程序测试。

## 二、从失稳点走到相图

**07 · 为什么出现有限波长｜出版页**

Leibler, L. (1980). [Theory of microphase separation in block copolymers](https://doi.org/10.1021/ma60078a047). *Macromolecules, 13*, 1602–1617.

画出对称二嵌段的二次系数随波矢的曲线。分别检查极小值的位置和极小值何时过零。前者给出长度尺度，后者给出均相的局部失稳条件。注意区分这两次运算。

**08 · 相图会漏掉什么｜出版页**

Matsen, M. W., & Schick, M. (1994). [Stable and unstable phases of a diblock copolymer melt](https://doi.org/10.1103/PhysRevLett.72.2660). *Physical Review Letters, 72*, 2660–2663.

标出双连续网络相（double gyroid，G）相邻的两种形貌。设想只让程序在层状和柱状结构间选最低自由能，再画一次边界。

**09 · 弱分离与强分离｜出版页**

Matsen, M. W., & Bates, F. S. (1996). [Unifying weak- and strong-segregation block copolymer theories](https://doi.org/10.1021/ma951138i). *Macromolecules, 29*, 1091–1098.

沿固定组成的竖线读平均场相图。记录文中检验过的网络相，尤其区分双金刚石网络和双 Gyroid。注意构象对称与 A、B 等体积分数是不同条件。

**10 · 相区很窄时怎样确认结果｜开放作者页和勘误**

Cochran, E. W., Garcia-Cervera, C. J., & Fredrickson, G. H. (2006). [Stability of the gyroid phase in diblock copolymers at strong segregation](https://doi.org/10.1021/ma0527707). *Macromolecules, 39*, 2449–2451. [作者页及论文](https://web.math.ucsb.edu/~cgarcia/Gyroid/) · [勘误，p. 4264](https://doi.org/10.1021/ma060970s)

对照 09，思考在 $\chi N=100$ 时怎样设计组成步长和分辨率检验。复现四阶算法前先看勘误，原文式 (6) 的右端和下标有误。

**11 · 收敛、局部稳定和全局稳定｜开放作者稿**

Ranjan, A., Qin, J., & Morse, D. C. (2008). [Linear response and stability of ordered phases of block copolymer melts](https://doi.org/10.1021/ma0714316). *Macromolecules, 41*, 942–954. [作者稿](https://arxiv.org/abs/0710.5551)

比较零晶体波矢和非零晶体波矢的扰动。思考为什么固定原胞和空间群的自洽迭代可能排除最危险的扰动。作者稿标题使用了 diblock。

## 三、把方程变成能检查的程序

**12 · 单步传播｜出版页**

Rasmussen, K. Ø., & Kalosakas, G. (2002). [Improved numerical algorithm for exploring block copolymer mesophases](https://doi.org/10.1002/polb.10238). *Journal of Polymer Science Part B: Polymer Physics, 40*, 1777–1783.

把传播一步拆成实空间乘势因子和傅里叶空间扩散。用常数场校验符号，再用非均匀场检查轮廓步长减半的误差。常数场无法充分暴露算符分裂误差。

**13 · 外层迭代｜出版页**

Thompson, R. B., Rasmussen, K. Ø., & Lookman, T. (2004). [Improved convergence in block copolymer self-consistent field theory by Anderson mixing](https://doi.org/10.1063/1.1629673). *The Journal of Chemical Physics, 120*, 31–34.

写出一次 Anderson 混合需要保存的历史量。在同一初值、网格和残差阈值下与线性混合比较。分别记录迭代次数、总时间和最终解，防止把落入另一分支误判为加速。

**14 · 从教学程序转到科研软件｜出版页**

Arora, A., Qin, J., Morse, D. C., Delaney, K. T., Fredrickson, G. H., Bates, F. S., & Dorfman, K. D. (2016). [Broadly accessible self-consistent field theory for block polymer materials discovery](https://doi.org/10.1021/acs.macromol.6b00107). *Macromolecules, 49*, 4675–4690.

重点读计算流程和输入输出。文献对应早期 PSCF，实际运行 C++ 版本时按下面的官方手册核对文件格式。

**15 · PSCF 实操｜开放软件和示例**

[明尼苏达大学项目页](https://pscf.cems.umn.edu/cpp) · [C++/CUDA 源码](https://github.com/dmorse/pscfpp) · [参数文件](https://dmorse.github.io/pscfpp-man/user_param_example_page.html) · [场文件](https://dmorse.github.io/pscfpp-man/user_field_basis_page.html)

1. 先看场文件中的一维层状例子，找出常数模与非零模。系数按对称基表示，不能直接当作实空间网格值。
2. 参数文件示例是三维双 Gyroid 的 AB/B 共混物。找出均聚物比例、嵌段长度、晶胞及网格，解释为什么不能直接和纯 AB 熔体比较自由能。
3. 自己做对照计算时选择相同模型和系综，固定周期、离散精度和单位后先核对平均组成与密度振幅，再比较相对均相的自由能。记录所用版本。仅有 CPU 时可查阅周期结构程序 pscf_rpc。

## 四、平均场的适用范围

**16 · 涨落如何移动有序–无序转变（ODT）｜出版页**

Fredrickson, G. H., & Helfand, E. (1987). [Fluctuation effects in the theory of microphase separation in block copolymers](https://doi.org/10.1063/1.453566). *The Journal of Chemical Physics, 87*, 697–705.

把对称链的转变位置、转变级别和散射峰高度同 07 对照。套用渐近修正前先把文中的链长参数换成同一约定，尤其注意不变聚合度 $\bar N$ 与实际化学重复单元数的区别。

**17 · 用模拟检验理论｜开放作者稿**

Glaser, J., Medapuram, P., Beardsley, T. M., Matsen, M. W., & Morse, D. C. (2014). [Universality of block copolymer melts](https://doi.org/10.1103/PhysRevLett.113.068302). *Physical Review Letters, 113*, 068302. [作者稿](https://arxiv.org/abs/1402.1118)

查看五种粗粒化模型如何比较。问自己两个问题，模型间的数据能否重合，重合后的曲线是否符合 16 的渐近表达式？这两个判断可以给出不同答案。

**18 · 场论模拟（FTS）｜大学存档**

Matsen, M. W. (2020). [Field theoretic approach for block polymer melts: SCFT and FTS](https://doi.org/10.1063/1.5145098). *The Journal of Chemical Physics, 152*, 110901. [滑铁卢大学存档](https://hdl.handle.net/10012/24618)

画出从同一场论配分函数出发的两条计算路线。标出哪一步只求鞍点，哪一步对场采样。阅读紫外发散讨论后，再判断网格加密对两种方法分别意味着什么。

## 五、按研究方向选读

**19 · 两种均聚物的界面｜出版页**

Helfand, E., & Tagami, Y. (1972). [Theory of the interface between immiscible polymers. II](https://doi.org/10.1063/1.1677735). *The Journal of Chemical Physics, 56*, 3592–3601.

把周期层状结构换成两端趋近不同体相的平面界面。列出计算界面张力要扣除的体相贡献，并检查盒内有几个界面。

**20 · 接枝链与聚合物刷｜出版页**

Milner, S. T., Witten, T. A., & Cates, M. E. (1988). [A parabolic density profile for grafted polymers](https://doi.org/10.1209/0295-5075/5/5/006). *Europhysics Letters, 5*, 413–418.

比较自由链和一端接枝链的起始条件。标出平面基底、单分散和强拉伸等限制，再解释为什么抛物线轮廓不能套用到任意刷层。

**21 · 薄膜限域｜开放预印本**

Geisinger, T., Müller, M., & Binder, K. (1999). [Symmetric diblock copolymers in thin films (I)](https://arxiv.org/abs/cond-mat/9906116). arXiv:cond-mat/9906116.

固定壁面偏好，沿膜厚方向读相图。比较平行层数变化和垂直层状结构的竞争，再分开记录平衡预测与蒙特卡洛淬火观察结果。

**22 · 支化链中的重复计算｜出版页**

Yong, D., & Kim, J. U. (2025). [Dynamic programming for chain propagator computation of branched block copolymers in polymer field theory simulations](https://doi.org/10.1021/acs.jctc.5c00103). *Journal of Chemical Theory and Computation, 21*, 3676–3690.

画一条有三条相同臂的星形链，给每一条有向边标出它依赖的子树。数一数哪些传播子可以复用，再尝试修改其中一条臂的长度。

**23 · 在 Python 中比较不同场论方法｜开放软件**

[polymerfts 源码、安装和示例说明](https://github.com/yongdd/polymerfts)提供 SCFT、Langevin FTS 等入口。先按项目说明找到 `examples/block_copolymer/scft/Lamella3D.py`，对照链模型、格点数、初值和胞长优化设置。更换方法时请核对观测量定义和统计误差。仓库示例路径可能随版本调整。

## 检索说明与使用边界

这是一份以自学和复现为目的的选读目录。检索截至 2026-12-30，使用英文题名和关键词在期刊官网、出版社、arXiv、PubMed、大学存档及软件项目中查找，并用 Crossref 核对 [19 条正式出版记录](../references.bib)，其中包括 10 的一条勘误。21 单列为预印本，视频与软件按原链接使用。

可用以下组合继续检索，按题名、作者和 DOI 合并同一作品的不同版本。

- `"self-consistent field" "Gaussian" "block copolymer" Schmid Matsen`
- `"microphase separation" Leibler fluctuation Helfand diblock ODT`
- `"polymer" "pseudospectral" "Anderson mixing" stability gyroid correction`
- `"PSCF" modified diffusion equations examples`、`polymerfts branched chain propagator`

选入能回答具体学习问题、可查证来源的理论论文、评述、教材和官方示例。排除与高分子无关的量子化学 SCF、来源不明的转载及重复版本。部分条目只核对了摘要或出版信息，导读不代表逐篇全文评审。Fortran PSCF 与 PSCF++ 的实测范围见[第 9 章](09-pscf.md)、[第 10 章](10-pscfpp.md)和[第 11 章](11-cmc.md)，其他外部求解器仅核对资料。以连续高斯链和中性熔体为主，对格点 SCF、半柔性链、电解质及动力学未做系统检索。资料检索、整理和导读写作有 AI 辅助，正式引用前应核对所用版本及勘误。
