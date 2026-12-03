# 根号三整数环的二元型常数等于六

令 $R=\mathbb Z[r]$，$r=\sqrt3$，$I_m=\langle1,\ldots,1\rangle$。记 $g_R(2)$ 为 $R$ 上可写成整线性型平方和的二元型中，最短表示长度的最大值。

**定理。** $g_R(2)=6$。若 $s>14$ 平方自由且 $3\nmid s$，则
$$
 P\!\left(\mathcal O_{\mathbb Q(\sqrt3,\sqrt s)}\right)=6.
$$
Krásenský、Yatsyna 在定理 1.4 后对这个二次域明确预期数值为 6，引理 5.1 给出七项上界。本定理的上界由下面的整格论证及有限精确计算得到。[Krásenský–Yatsyna 原文](https://arxiv.org/pdf/2112.15243#page=3)

## 归约和两个无界范围

写 $F=AX^2+2BXY+CY^2$，$D=AC-B^2$。可表示性给出两实处半正定，且 $A,C\in\mathbb Z+2r\mathbb Z$。零型显然；秩一时，在主理想环上取核的原始生成元并扩充为基，所余标量是平方和，$P(R)=3$。余下可设 $F$ 在两实处正定。设 $\mu=\min_{w\ne0} N(F(w))$，范数取两个实像之积。一个取得极小值的向量必原始，否则约去非单位公因子使范数严格下降。取它为首基向量，$N(A)=\mu$。[秩一归约](binary-finite-exceptions.md) · [Krásenský–Raška–Sgallová，二次子域的已知结果](https://arxiv.org/pdf/2105.08860)

令 $Q=\sqrt\mu,\ S=\sqrt{N(D)/\mu},\ H=D/A^2$。既有定理覆盖所有可表示的 $\mu\le1200$，不限制行列式；另一全称定理在 $\mu>500,\ S\ge90$ 时给出六项。Baeza、Coulangeon、Icaza、O'Ryan 的二元 Hermite–Humbert 常数给 $Q\le4S$。因此剩余范围为
$$
 1200<\mu<129600,\qquad Q/4\le S<90.
$$
乘两个基向量以适当单位，依次使 $A_\sigma/Q$ 和 $H_\sigma Q/S$ 介于 $(2+r)^{-1}$ 与 $2+r$ 之间。共轭及中心剪切使
$$
 A=a+2hr,\quad 0\le4h\le a,\qquad B=u+vr,\qquad B/A=b_0+b_1r,\quad -1/2\le b_i<1/2.
$$
共轭先于最后的剪切。写 $C=c+2er$。允许单位平衡的端点并列，重复代表不影响覆盖。[上轮完整区间与无界尾](binary-six-explicit-window.md) · [Humbert 常数的定义与数值](https://www.math.u-bordeaux.fr/~rcoulang/articles/coulangeon.pdf#page=5)

## 逐首项的全称六项条件

将六行的两列写成 $p+rq,m+rs$，其中 $p,q,m,s$ 为整数列向量。它们的整 Gram 矩阵为
$$
 G=\begin{pmatrix}a-3x&h&u-3z&v-t\\ h&x&t&z\\
 u-3z&t&c-3y&e\\ v-t&z&e&y\end{pmatrix}.
$$
任何这样的 $G$ 嵌入整数点积格 $\mathbb Z^6$ 就给出所需的六个 $R$-线性型。正定时，在所有素位局部可嵌入即可：局部表示给属内某格的表示，正定六维整幺模格的属只有标准格一个整类。也可先取有理嵌入再在六维标准空间内扩充为整幺模格。二进整种子的无穷提升、奇素数处模秩至少三的充分性及两种整体化的论证已在上轮给出。[局部到整体与单类性](binary-six-lifts.md)

本轮局部表为每个 $(a,h)$ 和每个 $(u\bmod2,v\bmod2,c\bmod4,e\bmod2)$ 给一个整数门槛 $k$。零表示全段成立，正值表示 $S\ge k$ 时成立。理由如下。选取正定的前二阶块 $T$，令 $d=\det T$。在奇 $p\nmid d$ 且 $d$ 为模 $p$ 平方时，$T$ 在 $I_6$ 中可取分裂四维补空间，两个双曲平面能表示剩余的任意二元块。其余 $p\nmid 2d$ 只有在同时整除两个 Schur 补不变量时才需筛；其不同素因子的乘积至多 $dS/\gcd(a,h,x)$。对 $p\mid d$ 单独筛 $t$。在两个实嵌入间选择加权最优的 $t$ 中心可同时控制投影损失，留下严格足够长的 $y$ 开区间。针对二进允许的整余类盒，程序用整数不等式结合奇素数覆盖积，逐头生成 $k$。有理首项及 $a=4h,\ u\equiv v\bmod2$ 可直接调用有理首项引理。[含步长、实损耗公式和覆盖积证明的局部定理](binary-third-local.md) · [从零生成门槛表](../../verification/binary-third-local/refine.py)

独立从 $a^2-12h^2$ 的原范围列得 24,652 个平衡首项，每项 32 类，共 788,864 类。776,851 类整段通过。余下 12,013 类分属 801 个非有理首项，逐类只需核验 $Q/4\le S<k$，其中 $k\le40$。这里使用与局部证明一致的 $H$ 平衡及剪切后的实际余类。[完整门槛表](../../verification/binary-third-local/head-cutoffs-refined.txt) · [门槛统计](../../verification/binary-third-local/results.json)

## 有限补段的穷尽及证书

令 $n=N(A)$，$m+lr=B^2\overline A$，置 $U=nc-m,\ V=2ne-l$。由 $D/A=(U+Vr)/n$，所有候选满足
$$
 U>0,\qquad n^3/16\le U^2-3V^2<(kn)^2,\qquad
 (a+4h)U\ge(2a+6h)V,\quad(a-4h)U\ge(6h-2a)V .
$$
末两式是 $H$ 平衡，因为 $H$ 的有理部分至少为根式系数绝对值的两倍。若 $a=4h$，第二式要求 $V\ge0$。此外 $|V|\le4kn$ 且 $U\le7kn$，由 $D/A=AH$ 的两个嵌入之比及单位界得到。中心化的 $B/A$ 恰给 $n$ 个 $B$ 剩余类。对固定的 $B,e,c\bmod4$，上述二次与线性界给出 $c=c_0+4j$ 的有限整区间。首项若取得真实极小值，则对所有 $i,j\in\{-1,0,1\}$ 还有 $N(F(i+jr,1))\ge n$。在该正定区间内，两实嵌入随 $c$ 增大，此九个条件只提高下端点。[端点及其整数实现](binary-third-heads.md)

对每个保留区间的首个 $c_0$，证书提供一组整数 $x,y,z,t$。逐个直接核验三件事。

1. $G(c_0)$ 的顺序主子式均为正。
2. 输入和这四个参数的二进余类符合上轮的一组原始整种子。
3. 划去 $G$ 的第三行后所得 $3\times4$ 整矩阵，其四个三阶子式的最大公因数是二的幂。

当 $c=c_0+4j,\ j\ge0$ 时，同一参数给 $G(c)=G(c_0)+4jE_{33}$。正定性和二进种子的同余条件保持，四个所选三阶子式也保持。因此每个奇素位的秩都至少三，前述局部整体论证适用于整个整数区间。所保存的每个证书都可在无须重新寻找提升的情况下核验。[全部射线的压缩整矩阵证书](../../verification/binary-third-cover/witnesses.bin.gz) · [直接子式与两个端点检查](../../verification/binary-third-cover/verify_rays.cpp)

801 个首项的 $B$ 剩余类总数为 4,996,255。门槛以下的正规候选中，111,809,171 个由上述九向量给出严格较短值，余下 **1,590,217** 个全部落入 **1,230,509** 条经验证的射线。第二个实现改为先枚举 $c$，对 $V$ 解上述不等式，再反推 $e$；对每个首项，它独立给出相同的候选数。回放器核对每条射线的两个端点、两侧紧邻的排除点、区间不重合以及整矩阵证书。合法互不相交的射线与独立目标集基数相等，故穷尽性不依赖哈希值。[独立计数](../../verification/binary-third-cover/recount.cpp) · [完整回放记录](../../verification/binary-third-cover/replay-results.json)

在这 1,590,217 个型中，**1,388,759** 个确有 $\mu=n$。为区别首项与真实极小值，若 $N(F(x,y))<n$，由 $F/A=(x+(B/A)y)^2+Hy^2$ 推出 $|N(y)|<4$；$y=0$ 不会降低范数。以共同单位约化 $(x,y)$ 后只需 $y=1,1+r,r$。对每个 $y$，两个嵌入的不等式给 $x=i+jr,\ |i|\le5,\ |j|\le3$。独立计数程序对每个保留型核对这 231 个值。全部 1,590,217 个型都已有六项证书，故确切极小值分类还可从上界证明中省去。[短向量界及更紧的 75 项检验](binary-third-genus.md)

以上处理了正规代表的每个取值范围，故 $g_R(2)\le6$。

## 六项下界及数域结论

已有固定型
$$
 (7+2r)X^2+2(5+r)XY+(10+2r)Y^2
$$
具有六项恒等式 $X^2+Y^2+Y^2+(X+Y)^2+((1+r)(X+Y))^2+(X-rY)^2$。五行首列在符号和置换下只有两种；给定次项的 1,840 个有序五行次列中，两种首列都没有满足指定内积的配对。此处另附实际重算。构造沿用 Dombek 命题 3.10 的候选；项目署名稿第 2 节已给出排除五行的纸面证明。合并两个不等式即得 $g_R(2)=6$。[原稿的恒等式及五项排除](../../papers/biquadratic-sums-of-squares/v2-authored/sections/02-gram.tex) · [独立下界核验](../../verification/binary-third-cover/lower-results.json) · [Dombek 原文](https://arxiv.org/abs/2506.20820)

对每个规范 $s>1$，相对整基 $\mathcal O_{K(3,s)}=R+R\theta_s$ 使任意标量平方和成为某个可表示二元型在 $(1,\theta_s)$ 的值，故 $P(\mathcal O_{K(3,s)})\le6$。当 $s>14$，已验收的逐参数六项下界给出反向不等式。由此可将上轮的充分稳定起点收紧为每个规范 $s>14$；$s=14$ 已知取值为 5。这个推论只涉及含 $\sqrt3$ 的数域族。[相对整基及专化](eventual-value.md) · [对所有规范参数的六项下界和文献归属](dombek.md) · [小数域的五平方分类](five-square-classification.md)

复核主定理所用的命令、运行数据、证据层级及独立交叉计算见[本轮审读](../../audits/open-directions/binary-third-round.md)。
