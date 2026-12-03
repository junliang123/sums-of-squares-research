# 根号三族第三轮验收材料

2026-12-03。本方向从共享归档 `dcbdc01`、上轮数学验收 `a0670c0` 继续。独立工作树的起步提交为 `cdf1bbe`。本轮得到项目内计算机辅助证明
$$
 g_{\mathbb Z[\sqrt3]}(2)=6,\qquad
 P(\mathcal O_{\mathbb Q(\sqrt3,\sqrt s)})=6\quad(s>14,\ s\ \text{平方自由},\ 3\nmid s).
$$
前者决定根号三族最终值。后者把该精确值推广到所有上述参数。纸面推导及有限证书已分开保存，外部同行评审与形式化核验仍待完成。[本轮定理、上下界与数域推论](../../research/open-directions/binary-third-exact-six.md) · [上一轮验收](binary-six-final-round.md)

## 上轮范围如何闭合

1. 秩至多一、所有可表示型的真实极小范数 $\mu\le1200$、以及 $\mu>500$ 且 $S=\sqrt{N(D)/\mu}\ge90$，沿用既有证明。对剩余型取到极小值的整基首项 $A=a+2h\sqrt3$，平衡 $A,H=D/A^2$，中心化 $B/A$。从 $Q=\sqrt\mu\le4S$ 得上轮的真窗口 $1200<\mu<129600,\ Q/4\le S<90$。本轮另外重跑了既有的首项证据集成检查。[无界端和已有有限段](../../research/open-directions/binary-six-explicit-window.md)
2. 对这一范围的全部 24,652 个平衡首项、每头 32 个模类，建立分头的充分阈值。奇素位排除不能产生障碍的平方行列式头块，二进同步选择 $z,t,y$ 的允许等差数列；在两个实嵌入的加权中心选 $t$，严格保留 Schur 补正定区间。精表中阈值为零的 776,851 类完全闭合。12,013 个其余类只需查各自的严格下段，涉及 801 个头，$\mu\le22200,\ S<40,\ N(D)<33766200$。升序逐带检查重新核对了 4,947,327 个区间与余类组合。独立的禁段周期核验有 5,129 个，覆盖积检查有 80,068 个。另一个实现覆盖 $d\le10800$ 的全部非平方情形，检查了 80,074 个长度与覆盖积组合。[局部筛推导](../../research/open-directions/binary-third-local.md) · [升序检查](../../verification/binary-third-local/band-results.json) · [独立素积复核](../../verification/binary-third-genus/local-audit.json)
3. 以原余类和平衡 $H$ 列出有限补段。九个显式向量排除 111,809,171 个严格小于所给首项的情形；其余 1,590,217 个候选全部有六项整提升。首个 $c$ 的四参数证书使同模类的 $c+4j$ 同时可用，共 1,230,509 条射线。每条检查正定、二进可提升性及不随 $c$ 改变的 $3\times3$ 子式的最大公因数。[射线定理](../../research/open-directions/binary-third-heads.md) · [801 个首项的逐头统计](../../verification/binary-third-cover/results.json)
4. 回放时直接读取 4,951,039 字节的压缩证书，逐条重建矩阵，检查两个包含端点、两侧同余邻点及各射线不重叠。随后以 $c$ 为外层坐标从另一组不等式求 $e$，逐头计数相等。收录集合是独立计数域的子集，且基数相同，所以全域覆盖；这一论证不需要假设指纹无碰撞。清点证书时还核算每个型是否真由首项取得极小值。[证书文件](../../verification/binary-third-cover/witnesses.bin.gz) · [回放器](../../verification/binary-third-cover/replay.py) · [实跑结果](../../verification/binary-third-cover/replay-results.json)
5. 下界用固定型 $(A,B,C)=(7+2\sqrt3,5+\sqrt3,10+2\sqrt3)$。六项恒等式及排除五行已在署名稿证明。本轮把所有五行首列按符号、置换约到两种，对 1,840 种有序次列重新配对，两个命中数均为零。候选的来源为 Dombek 命题 3.10，Krásenský–Yatsyna 对此二元型常数给出了原七项上界并预期为六。Krásenský、Raška、Sgallová 的数域见证、Dombek 的小迹计算及既有五平方分类保持原归属。[纸面排除](../../papers/biquadratic-sums-of-squares/v2-authored/sections/02-gram.tex) · [本轮独立重算](../../verification/binary-third-cover/lower-results.json) · [Krásenský–Yatsyna 原文](https://arxiv.org/pdf/2112.15243#page=3) · [Dombek 原文](https://arxiv.org/abs/2506.20820)

## 真极小值与较大规模的交叉证明

上轮示范首项的范数 637 已由小范数定理覆盖。本轮对归档中的每个保留型都检查了真实极小值。由完成平方，若有更短向量 $(x,y)$，必有 $|N(y)|<4$。约去共同单位后，$y$ 仅取 $1,1+\sqrt3,\sqrt3$，各自的 $x$ 在明确有界的盒中。直接的 231 次比较与另一套至多 75 次比较程序，对每个首项均给出相同计数。在 1,590,217 个候选中，1,388,759 个满足 $N(A)=\mu$；把实际 $\mu$ 代回上轮真窗口后，共有 1,574,167 个在其中。全称上界只需要已据证书覆盖这整个超集。举例 $A=53+10\sqrt3,\ B=36+30\sqrt3$，$C=84+28\sqrt3$ 时 $\mu=N(A)=2509$，而 $C=76+28\sqrt3$ 时 $N(A)=2509,\mu=1269$。[最小值引理和显式例子](../../research/open-directions/binary-third-genus.md) · [归档全量重算](../../verification/binary-third-genus/archive-minimum.json)

另用保持 $K=D/A$ 平衡的约化，舍去分头余类，按统一上界作交叉覆盖。有理极小首项直接可解。非有理首项分两段穷尽：$1200<N(A)\le2500,\ S<50$ 的 245 个头，以及 $2500<N(A)\le25600,\ S<40$ 的 4,365 个头。这两段的 428,622,417 个保留候选由 203,629,689 条射线覆盖，每条经第二套整矩阵和端点检查；候选数亦按 $c$ 优先逐头核对。因 $S<40$ 时 $Q\le4S<160$，从分头定理取公共起点 $40$ 即可接上这个较大的补段。此交叉证明和主证明共用局部上界与射线引理，有限端有各自的归一化和目标集合。[统一补段证明与复跑命令](../../research/open-directions/binary-third-heads.md) · [逐条矩阵核验](../../verification/binary-third-heads/uniform-audit-results.json)

## 复跑

以下命令在本方向工作树根目录运行。主证书使用带断言的 Python 3、C++17 编译器 `g++` 和标准库。额外的 75 点向量化交叉计数使用 NumPy。冻结版门槛表 SHA-256 为 `49494e5eea6cd9009b893eabda157846e843efe13681ec7c114b2e4f97636626`；压缩射线证书 SHA-256 为 `3b2df04a90e20b01336fd3458fcc8028cfcfdb58b5ac5bebb0adc7315e6f798a`。

~~~powershell
py -3 -B verification/binary-third-local/refine.py
py -3 -B verification/binary-third-local/bands.py
py -3 -B verification/binary-third-local/audit.py
py -3 -B verification/binary-third-cover/replay.py --jobs 6
py -3 -B verification/binary-third-cover/lower.py
~~~

从头寻找同一批提升并生成压缩包时，运行 `py -3 -B verification/binary-third-cover/cover.py --jobs 6`。对每个型重新计算真实极小值，可再运行 `py -3 -B verification/binary-third-genus/archive_minimum.py`。更大补段的全部命令见射线分稿最后一节。证书包由魔数 `SQ6RAY01`、32 位头数、每头的 `(a,h,射线数)` 和连续九元组组成。头记为两个无符号 16 位整数及一个无符号 32 位整数；每条射线依次保存 $u,v,c,e,\text{长度},x,y,z,t$ 九个有符号 16 位整数，全用小端序再 gzip 压缩。

项目内该精确值及其数域推论已闭合。$K(3,7)$ 的四平方上界属于另一问题。本次公开版附可复算证书。
