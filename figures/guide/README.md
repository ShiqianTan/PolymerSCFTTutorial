# 教学图来源

[图解入门](../../docs/visual-guide.md) · [数值绘图脚本](../../examples/guide.py)

- [diblock.png](diblock.png) 使用内置 imagegen 生成。珠链的数目、比例和界面宽度仅作示意，不能据此读出组分比例、密度或动力学。
- [chain.png](chain.png) 与 [cycle.png](cycle.png) 使用一维层状求解器的场和传播子。
- [files.png](files.png) 读取 Fortran PSCF 归档内的层状单点日志和结果。
- [selection.png](selection.png) 使用 Python 加密扫描的晶胞试算和自由能差。

在仓库根目录执行 `python3 examples/guide.py` 可重画后四张。首张插画的完整生成提示词如下。

> Scientific educational illustration for a polymer physics textbook, wide horizontal landscape white background, precise and clean 3D scientific cutaway rendering with subtle ambient occlusion. Show exactly three simple objects arranged left to right, evenly spaced, floating on the same white baseline with ample white margins, like three figures in a textbook, no visible panels, NO text, letters, numbers, arrows, legend or watermarks. Left object: one isolated flexible AB diblock copolymer chain, a single continuous gently meandering strand of touching smooth spheres, first half all deep teal beads and second half all warm orange beads with exactly one junction between colors and two free ends, a gentle irregular winding shape. Center: an isometric cube of disordered polymer melt filled edge to edge with many randomly entangled fine teal and orange bead chains, both colors well mixed throughout, no macroscopic boundary, no container walls. Right: an isometric cube of the same size and viewing angle filled with similar fine teal and orange bead chains but segregated into equal alternating flat horizontal lamellae, six bands total, alternating teal, orange, teal, orange, teal, orange from top to bottom. Maintain a subtle molecular texture of individual beads throughout each domain. Clear separation between the three objects, crisp accurate edges, calm natural studio lighting, professional journal graphical abstract.
