# 根号三整数环上潜在七项型的显式有限区间

取 $`R=\mathbb Z[r]`$，$`r=\sqrt3,\ \epsilon=2+r`$。写二元型为
$$
F=AX^2+2BXY+CY^2,\quad A=a+2hr,\quad B=u+vr,\quad C=c+2er,\quad D=AC-B^2 .
$$
以下假设 $`F`$ 在两个实处均正定。上述整系数对角形式等价于对角元模二为平方，是每个可表示型的必要条件。设 $`N`$ 表示绝对范数，$`\mu=\min_{w\in R^2\setminus\{0\}}N(F(w))`$，令
$$
Q=\sqrt{\mu},\qquad S=\sqrt{N(D)/\mu}.
$$

**粗窗口定理。** 若 $`\mu>500`$ 且 $`S\ge356`$，则 $`F`$ 由六个整线性型的平方表示。粗窗口结合既有小极小值定理已经给出
$$
500<\mu<2\,027\,776,\qquad
\mu^2/16\le N(D)<126\,736\mu .
$$
特别有 $`N(D)<256\,992\,219\,136`$。这组数字不使用 ELMW 的误差常数。已有小极小值结论对可表示型成立；本定理的大区间只要求上述正定性及对角同余。[已验证的小极小值定理](k313-binary.md) · [各素位的 Gram 提升与余类](binary-six-lifts.md) · [区间的有理数核验](../../verification/binary-six-window/results.json)

**最终窗口定理。** 同样的假设下，$`S\ge90`$ 即足以六项。分稿在 $`90\le S<356`$ 的 231,952 个单位边长矩形上精化了实误差、二进许可余类和奇素数的覆盖长度；其中 8,312 个矩形另按实际首系数处理。两段在 356 相接。因此七项例外必须有 $`\mu<129\,600`$、$`\mu^2/16\le N(D)<8100\mu`$，特别是 $`N(D)<1\,049\,760\,000`$。[精化窗口与证明](binary-six-lifts.md) · [实际运行证书](../../verification/binary-six-lifts/window.json)

**小极小值的完整补段。** 对可表示型，$`\mu\le1200`$ 现在均可六项，不限 $`N(D)`$。将既有首列及有限补段算法用于 130 个新非有理平衡首项；有理首项沿用 $`n\le50`$ 的定理。对每个已覆盖的内积余类，首列剪切保持行列式；若 $`D-D_0`$ 全正或为零，三元格表示余下标量。约化后未受这些 $`D_0`$ 支配的有限补段逐个测试。[首列、余类与有限补段的论证](k313-binary.md) 唯一遗漏内积的首项 $`28+6\sqrt3`$ 由独立的全称尾和完整 864,780 项计算补齐。故经过本轮核验后的七项例外下端为 $`1200<\mu`$。[各首项及特殊情形的完整论证与再现入口](../../audits/open-directions/binary-six-final-round.md) · [依赖与结果](../../verification/binary-six-window/release-results.json)

## 整基及实中心

$`R`$ 为主理想环。极小向量的两坐标互素，否则除以公因子会严格减小正整数范数。将它扩充成整基，使 $`N(A)=\mu`$。对两实嵌入组成的二元 Humbert 型，Baeza、Coulangeon、Icaza、O'Ryan 给出的此域 Hermite–Humbert 常数为 4，故 $`\mu\le4\sqrt{N(D)}`$，即 $`Q\le4S`$。乘第一变量以单位使 $`A_\sigma/Q\in[\epsilon^{-1},\epsilon]`$，于是 $`Q\le a\le2Q`$。再乘第二变量以单位，使 $`H=D/A^2`$ 满足 $`H_\sigma/(S/Q)\in[\epsilon^{-1},\epsilon]`$。这些归一化保留两个范数。特别地
$$
\frac{1}{2}\operatorname{Tr}(D/A)\le7 S ,
$$
因为 $`D/A=AH`$ 的两个嵌入之积是 $`S^2`$，各自在 $`[S/\epsilon^2,S\epsilon^2]`$ 内，且 $`(\epsilon^2+\epsilon^{-2})/2=7`$。[Hermite’s Constant for Quadratic Number Fields](https://doi.org/10.1080/10586458.2001.10504674) · [Coulangeon，定理 5 及常数表](https://www.math.u-bordeaux.fr/~rcoulang/articles/coulangeon.pdf#page=5)

沿用分稿中四列 $`p,q,m,n`$ 的整 Gram 提升 $`G=\left(\begin{smallmatrix}T&M\\M^\top&L\end{smallmatrix}\right)`$，其中
$$
T=\begin{pmatrix}a-3x&h\\h&x\end{pmatrix},\quad
M=\begin{pmatrix}u-3z&v-t\\t&z\end{pmatrix},\quad
L=\begin{pmatrix}c-3y&e\\e&y\end{pmatrix}.
$$
四列表示 $`p+rq,\ m+rn`$。对所有 256 组输入余类，有限证书给出二进可嵌入的提升，规定 $`x,y\bmod4,\ z,t\bmod2`$。用分稿的近中心引理同时选 $`x`$ 及容许它的证书，使 $`|x-a/6|\le2`$，且 $`\gcd(x,a)`$ 无奇素因子。此时
$$
d=\det T=\frac{Q^2}{12}-3(x-a/6)^2\ge \frac{Q^2-144}{12}>0 .
$$
$`T`$ 正定且模任何奇素数秩至少一。其余三个参数沿所选证书规定的同余类变化。下文需要的 $`g(n)`$ 是一个保证任意连续 $`g(n)`$ 个整数足够避开给定禁类的界，每个奇素数至多禁一个剩余类，全部有关素数的乘积不超过 $`n`$。[模二表、提升证明及近中心引理](binary-six-lifts.md)

写 $`B/A=b_0+b_1r`$。把第二列的两个实投影沿第一列放置，给出中心 $`M_*=TJ`$，其中
$$
J=\begin{pmatrix}b_0&b_1\\3b_1&b_0\end{pmatrix}.
$$
由于 $`B=A(b_0+b_1r)`$，$`M_*`$ 确有上式 $`M`$ 的结构。记其参数为 $`t_*,z_*`$，置 $`\delta t=t-t_*,\ \delta z=z-z_*`$。先在规定奇偶类中取离 $`z_*`$ 最近的 $`z`$。对每个奇 $`p\mid d`$，分稿证明固定 $`z`$ 后 $`t\bmod p`$ 至多禁一个值即可保证 $`\operatorname{rank}(G\bmod p)\ge3`$。在指定奇偶类的等差数列上取离 $`t_*`$ 最近的 $`g(d)`$ 个连续项。步长 2 在奇素数处可逆，故其中有合适的 $`t`$，且
$$
|\delta z|\le1,\qquad |\delta t|\le g(d).
$$

令 $`K=M^\top\operatorname{adj}(T)M`$，定义剩余的实标量
$$
\gamma_\sigma=C_\sigma-(1,\sigma r)K(1,\sigma r)^\top/d
=(D/A)_\sigma-\frac{A_\sigma}{d}(\delta t+\sigma r\,\delta z)^2,\quad \sigma=\pm1.
$$
这里 $`\sigma r`$ 表示 $`+\sqrt3`$ 或 $`-\sqrt3`$。事实上 $`(M-M_*)(1,\sigma r)^\top=(-\sigma r,1)^\top(\delta t+\sigma r\,\delta z)`$。中心与差的交叉内积为零，因为 $`J(1,\sigma r)^\top=(b_0+\sigma r b_1)(1,\sigma r)^\top`$。同时 $`(-\sigma r,1)\operatorname{adj}(T)(-\sigma r,1)^\top=A_\sigma`$。

由 $`H_\sigma\ge S/(\epsilon Q)`$ 且 $`\epsilon<15/4`$，相对损失至多是 $`E/S`$，其中可取
$$
E=\frac{45Q\,(g(d)+2)^2}{Q^2-144}.
$$
当 $`S>E`$ 时，两处 $`\gamma_\sigma>0`$，而 $`\sqrt{\gamma_+\gamma_-}\ge S-E`$。设 $`K/d=(k_{ij})`$ 且 $`P=dc-K_{11}-3K_{22}`$。这里 $`K_{ij}`$ 是整矩阵 $`K`$ 的条目。令 $`w=y-k_{22}`$。最后一个 Schur 补写为 $`\left(\begin{smallmatrix}P/d-3w&e-k_{12}\\e-k_{12}&w\end{smallmatrix}\right)`$。它严格正定的 $`y`$ 构成一个开区间，长度为 $`\sqrt{\gamma_+\gamma_-}/3`$。由上面的两实嵌入，
$$
0<P=d(\gamma_++\gamma_-)/2\le7dS\le7Q^2S/12 .
$$
对 $`p\nmid 2d`$，若全矩阵模 $`p`$ 秩小于三，则 Schur 补模 $`p`$ 是零。因此 $`p\mid P`$ 且 $`y\equiv k_{22}\bmod p`$，只禁一个剩余类。若
$$
S>E+12\,g(P),\tag{1}
$$
上述实开区间含有指定模四类中至少 $`g(P)`$ 个连续项，可同时避开全部禁类。这样 $`G`$ 实正定，在 2 处有已选证书，在每一奇素处模 $`p`$ 秩至少三，故 $`G`$ 可嵌入六个整数平方，进而 $`F`$ 可嵌入六个 $`R`$-平方。[奇处的秩三引理与局部到整体](binary-six-lifts.md)

## 对不等式 (1) 的全范围核验

下述界适用于任意禁类，因为中国剩余定理把各禁类平移到零。若有关奇素数为 $`p_1,\ldots,p_k`$，长度 $`m`$ 的区间中避开它们的点数至少为 $`m\prod(1-1/p_i)-2^k`$，来自逐项容斥。用能放入乘积预算的最小奇素数列表即可控制最坏的 $`2^k\prod p_i/(p_i-1)`$。从而对 $`n\ge1`$ 可取 $`g(n)\le1+8n^{1/4}`$：在 $`p\ge23`$ 时有 $`2p/(p-1)\le p^{1/4}`$，较小素数的修正常数的四次幂是 $`33799462929499267/8358844170240<8^4`$。

在有限区间，再按 $`W=3,15,105`$ 对全部剩余类直接计数。对任一连续区间，先取与 $`W`$ 互素的项数的最小值。对余下每个 $`p`$，它的禁项是步长 $`p`$ 的数列，与 $`W`$ 互素的项数不超过长度 $`\lceil m/p\rceil`$ 的连续区间中相应项数的最大值；这是因为 $`p`$ 在模 $`W`$ 可逆，经平移可把各禁类同时变成零。其余素数仍用不超过预算的最小素数列表和并集界。这个程序只缩短上述充分长度。

当 $`S\ge2^{32}`$ 时，$`g(d)+2\le11\sqrt Q`$，且 $`45Q^2/(Q^2-144)\le81`$（$`Q>22`$），故 $`E\le81\cdot121`$。又 $`P<16 S^3`$，所以 $`12g(P)\le12+192S^{3/4}`$。由 $`S^{1/4}\ge256`$ 即得 (1)。其余 $`356\le S<2^{32}`$ 由有理端点矩形覆盖；在每个矩形取最大的乘积预算，取 $`S`$ 下端及递减函数 $`45Q/(Q^2-144)`$ 在 $`Q`$ 下端的值，严格检验 (1)。17,246 个非空矩形全部通过。检查只用整数与分数。至此覆盖任意大的范数。结合 $`Q\le4S`$ 得开头的必要条件。[逐区间程序](../../verification/binary-six-window/check.py) · [实际端点及最小严格余量](../../verification/binary-six-window/results.json)

## 剩余的有限判定

在取得极小值的基中共轭，使 $`h\ge0`$。迹最小给出 $`4h\le a`$。剪切第二个基向量可令 $`B/A`$ 的两个有理坐标均在 $`[-1/2,1/2)`$。于是 $`|B_\sigma/A_\sigma|\le(1+r)/2`$，
$$
a\le2Q,\qquad C_\sigma
=A_\sigma\big((B_\sigma/A_\sigma)^2+H_\sigma\big)<7Q+14S .
$$
代入精化界 $`Q<360,S<90`$，可取 $`a<720,c<3780`$。还可对迹直接取界。写 $`B/A=b_0+b_1r`$，则 $`|b_i|\le1/2`$，故 $`B^2/A`$ 的有理部分
$$
a(b_0^2+3b_1^2)+12h b_0 b_1\le a+3h\le7a/4.
$$
加上 $`D/A`$ 的有理部分不超过 $`7S`$，得 $`c<1890`$。由 $`B=A(b_0+b_1r)`$ 和 $`C`$ 全正，六个参数满足
$$
0<a<720,\quad 0\le h<180,\quad |u|<900,\quad |v|<540,\quad 0<c<1890,\quad |e|<546.
$$
逐个正定型只需遍历非负主对角与 Cauchy 界所给的全部 $`x,y,z,t`$。有半正定秩至多三提升则由 Ko 至多六项；满秩用分稿的有理 Hilbert 符号判据。若至少有一个半正定提升且所有提升都不能嵌入六平方，则 Ko 的四元七平方定理给出七项表示。若不存在半正定提升，该型不能表示。可在任一首系数及内积切片运行此完全判定，无须预先证实此首系数恰为极小值。尚须排净全部切片，或找出一个确需七项的型。命令 `py -3 verification/binary-six-window/decide.py --form a h u v c e` 完整判定单个整数参数组；`--slice a h u v` 穷尽该首项与中心内积下满足剩余范数条件的全部次项。已完整复跑 $`(a,h,u,v)=(35,7,3,-1)`$ 的一个切片。[逐型与逐切片程序](../../verification/binary-six-window/decide.py) · [该切片结果](../../verification/binary-six-window/slice-results.json) [单个提升的 Hilbert 符号判据](binary-seven-search.md)

**根号三族的统一稳定起点。** 对每个规范参数 $`s\ge4\,631\,891\,364`$，有
$$
 P\big(\mathcal O_{\mathbb Q(\sqrt3,\sqrt s)}\big)=g_R(2).
$$
若 $`g_R(2)=6`$，专化上界与所有规范 $`s>14`$ 的六项下界即给等式。若 $`g_R(2)=7`$，取达到七项的二元型。秩一型可用三项，故所取型正定，可在上面的整基中使 $`a<720,\ c<1890`$。两个对角元全正，每个嵌入值分别小于其迹 $`2a,2c`$，故旧专化定理中的 $`M=\max_\sigma(A_\sigma,C_\sigma)<3780`$。对 $`s\ge324\cdot3781^2=4\,631\,891\,364`$，以 $`\theta_s`$ 专化保持这个型的最短平方长度；配合所有标量的上界，即得等式。这里给出一个充分的稳定起点，最佳起点仍未知。[固定型的专化定理](eventual-value.md) · [规范参数的六项下界](dombek.md)

**有理极小首项的推论。** 若 $`F`$ 可表示且某个取得极小范数的向量之值是有理整数 $`n>0`$，则至多六项，与 $`n`$ 的大小无关。此时 $`\mu=n^2`$；对 $`n\ge12`$ 有 $`N(D)\ge n^4/16\ge9n^2`$，可应用有理首项的三维提升区间。较小的 $`n`$ 已由早期证书覆盖。[有理首项区间及有限段](rational-leading.md)

更一般地，若某个取得极小值的首项为 $`A=n\alpha^2`$，其中 $`n`$ 为正有理整数、$`0\ne\alpha\in R`$，且在同一基中 $`\alpha\mid B`$，则每个这样的可表示型也至多六项。把第一列除以 $`\alpha`$ 后，目标首项为 $`n`$，内积为 $`B/\alpha`$，次项仍为 $`C`$。有理首项的整数 Schur 区间直接产生六个整行，所需条件是 $`N(D)/N(\alpha)^2\ge9n^2`$，即 $`S\ge3`$；这一步无须预知新目标可表示。乘回第一列得到原型。若 $`\mu>500`$，则 $`S\ge Q/4>3`$，余下情形由旧小极小值定理覆盖。特别地，边界首项 $`A=h(1\pm r)^2`$ 且 $`1\pm r\mid B`$ 可由此排除。
