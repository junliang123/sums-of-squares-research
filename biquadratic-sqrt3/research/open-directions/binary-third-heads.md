# 根号三二元型的固定三行余因子与整条六平方射线

取 $R=\mathbb Z[r]$，$r=\sqrt3$。对两个实处均正定且模二对角为平方的二元型
$$
 F=AX^2+2BXY+CY^2,\quad A=a+2hr,\quad B=u+vr,\quad C=c+2er,\quad D=AC-B^2,
$$
取极小范数向量并扩充成整基，令 $N=N(A)=\mu(F),\ S=\sqrt{N(D)/N}$。首项经单位平方平衡与共轭，可取 $0\le4h\le a$。本节只处理正定型；域上秩至多一的可表示型已有三项界。有理极小首项的全称六项结论同样沿用前稿。[已有极小范数约化、秩一及有理首项结论](binary-six-explicit-window.md) · [第二轮验收](../../audits/open-directions/binary-six-final-round.md)

**统一有限段定理。** 两个区间 $1200<N\le2500,\ S<50$ 与 $2500<N\le25600,\ S<40$ 中的每个上述型都有六项表示。证明用 $N$ 的极小性、Hermite–Humbert 界 $N\le4\sqrt{N(D)}$ 与对角同余。由后一不等式，$S<40$ 必有 $N\le 16S^2<25600$。本轮精化表的最大截止值为 40，另一稿已证明在 $N>1200,\ S\ge40$ 必有六项。结合已有 $\mu\le1200$ 定理与秩一结论，所有可表示二元型均至多六项；已知六项下界给 $g_R(2)=6$。本稿对整个 $S<40$ 的部分统一平衡 $D/A$，只用精化表的最大值来拼接。[精化表和全称窗口证明](binary-third-local.md) · [全部 24,652 行的临界值记录](../../verification/binary-third-local/results.json) · [六项下界和稳定性](eventual-value.md)

## 不依赖于变量 $c$ 的充分证书

令 $p=a-3x,\ l=u-3z,\ m=v-t$。在列顺序 $P,Q,M,Z$ 中的整数提升是
$$
 G(c)=\begin{pmatrix}
 p&h&l&m\\h&x&t&z\\l&t&c-3y&e\\m&z&e&y
 \end{pmatrix}.
$$
由四列回到两列 $P+rQ,\ M+rZ$ 即得所需的 $R$-平方表示。固定 $a,h,u,v,e$ 及整数 $x,y,z,t$。

**射线引理。** 假设 $G(c_0)>0$，其在 2 处满足已验证的原始种子条件，并且删去第三行后余下的三行的全部四个三阶子式之最大公因数为二的幂（包括 1）。则对每个整数 $k\ge0$，$G(c_0+4k)$ 都在 $\mathbb Z^6$ 有整数点积表示。

事实上 $G(c_0+4k)-G(c_0)=4k E_{33}$ 半正定，故实处仍正定。二进种子只看对角模四、非对角模二，也保持有效。在每个奇素数处，三个固定行的某一个三阶子式可逆，故模 $p$ 的秩至少三，给出局部六项嵌入。既有局部整体论证由标准六方的属单类性得到整数嵌入。引理只使用同一组四参数，可覆盖未预设上端的整条射线。[二进种子、奇处秩三引理及整体化](binary-six-lifts.md)

程序取 $d=px-h^2>0,\ x>0$，记 $L=\left(\begin{smallmatrix}l&m\\t&z\end{smallmatrix}\right)$，$L^\top\left(\begin{smallmatrix}x&-h\\-h&p\end{smallmatrix}\right)L=\left(\begin{smallmatrix}P_0&R_0\\R_0&Q_0\end{smallmatrix}\right)$。用
$$
 \alpha=d(c_0-3y)-P_0,\quad \beta=de-R_0,\quad \gamma=dy-Q_0
$$
检查 $\alpha,\gamma>0,\ \alpha\gamma>\beta^2$。三个固定行的四个子式可取
$$
 \begin{split}
 &h(ty-ze)-l(xy-z^2)+m(xe-tz),\\
 &p(ty-ze)-l(hy-zm)+m(he-tm),\qquad \gamma,\quad \beta .
 \end{split}
$$
搜索按 $x$ 使 $d$ 递减的次序，先取最接近投影中心的 $z,t$，再按需扩展两个整数单位，并在最后一个实区间中点周围枚举候选 $y$。这些搜索半径只决定发现证书的速度；每一条实际需要的射线都找到证书。[整系数运算及完整射线核验器](../../verification/binary-third-heads/frontier.cpp)

## 有限区域及独立计数

先将第二变量乘一单位，使 $K=D/A$ 的两个实嵌入平衡；再剪切使 $B/A=(b_0+b_1r)/N$ 的两个有理坐标落入 $[-1/2,1/2)$。剪切保持 $D$。$b_0=au-6hv,\ b_1=av-2hu$，由此得到恰 $N$ 个剩余类，并有 $2|u|\le a+6h,\ 2|v|\le a+2h$。写
$$
 M_0+M_1r=B^2\overline A,\quad U=Nc-M_0,\quad V=2Ne-M_1 .
$$
则 $K=(U+Vr)/N$。单位平方平衡给 $U\ge2|V|$；Hermite–Humbert 界给 $S^2\ge N/16$。对于严格上限 $S<s$，这些条件合成
$$
 U>0,\quad 2|V|\le U,\quad N^3\le16(U^2-3V^2),\quad U^2-3V^2<N^2s^2 .
$$
从而 $|V|\le Ns$。固定 $u,v,e$ 后，通过整数平方根得到 $c$ 的全部连续整数区间。对每个 $k=i+jr,\ |i|,|j|\le1$，由 $N(F(k,1))\ge N(A)$ 增加一次下界。具体地，若 $2Bk+Ak^2=g+fr$，则 $c+g>0$，须有 $c\ge\lceil\sqrt{N+3(2e+f)^2}\rceil-g$。将剩下的整数区间按 $c\bmod4$ 分至多四条射线。每类只在最小元素上寻找射线引理的证书。[枚举入口](../../verification/binary-third-heads/check.py)

独立程序交换外层变量，先由 $0<U<2Ns$ 按 $c$ 枚举，再由上述三条不等式解出 $V$ 的至多两个整数区间。对区间内各 $e$ 直接计算九个 $N(F(k,1))$，逐头对照原程序保留的规模和因更短向量排除的规模。[独立计数方法](../../verification/binary-third-heads/recount.cpp) · [逐头比较](../../verification/binary-third-heads/recount.py)

在 $1200<N\le2500,\ S<50$ 的全部 245 个非有理平衡首项上，共有 455,118 个中心内积类。九个短向量条件排除 166,552,258 个目标。余下 245,177,148 个目标组成 82,569,947 条非空射线段，全部在各自起点取得证书。程序按首项记录计数，按实际顺序混合每个起点、段长以及四个见证参数。射线流摘要用于发现复跑差异；完整数学检查由上述整数等式、不等式及种子条件给出。[完整结果](../../verification/binary-third-heads/results.json) · [独立逐头复算](../../verification/binary-third-heads/recount-results.json)

## 按模类使用不同上限

上面的统一临界值允许平衡 $K=D/A$。若与在 $H=D/A^2$ 平衡基中逐模类推得的上界拼接，则需要在同样的基中枚举。本程序的单首项模式接收 32 个非负整数 $s_{u\bmod2,v\bmod2,c\bmod4,e\bmod2}$；零跳过该类，正整数表示严格上限 $S<s$。先平衡 $H$，再剪切 $B$。由于 $H$ 的分子正比于 $(a-2hr)(U+Vr)$，平衡条件恰给
$$
 (a+4h)U\ge(2a+6h)V,\qquad (a-4h)U\ge(6h-2a)V .
$$
在 $a=4h$ 时，第二式化为 $V\ge0$。由平衡的 $A$ 与 $H$ 得 $K_\sigma/S\in[\epsilon^{-2},\epsilon^2]$，$\epsilon=2+r$，故 $|V|\le4Ns$。固定 $e$ 仍只需对 $U$ 增加整数下界，再按实际输入模类取严格上界。各有限段因而与在 $S\ge s$ 建立的全称结论无缝相接。[单头模式及可选的独立证书钩子](../../verification/binary-third-heads/frontier.cpp)

## 整数运算范围

在带断言的 C++17 编译中，输入限定 $a\le720,\ 0<h\le a/4$ 及整数 $0\le s\le90$。模类的 $16s^2\le N$ 时无须搜索；实际搜索时 $N<129600$。整除、平方根与子式均以有符号 64 位整数精确计算，浮点平方根只给初值，随后用整数平方校正。计数使用同一有符号类型；每头最多 $N$ 个 $B$，每 $B$ 的 $e$ 只有不超过 $4s+1$ 个，$0<c\le1890$，故单头计数小于 $9\cdot10^{10}$。仅流摘要采用无符号 64 位按模 $2^{64}$ 更新。

在中心化的 $B$ 中，$|u|\le900,\ |v|\le540$，所以 $|M_0|\le1260N,\ |M_1|\le720N$。在两种平衡模式均有 $|V|\le360N,\ |e|\le540$。搜索下端用的根号数 $3V^2+\lceil N^3/16\rceil<6.7\cdot10^{15}$，上端 $3V^2+s^2N^2<6.7\cdot10^{15}$。上端给 $U\le630N$，故 $c\le1890$；线性墙分子绝对值小于 $1.2\cdot10^{11}$。独立计数程序只用于 $K$ 平衡，$U\le2sN$ 给 $16U^2<8.8\cdot10^{15}$。

实际头块有 $x\le239,\ p<720,\ d\le10800$。按程序所取中心与外移半径，$|z|\le212,\ |t|\le451,\ |l|\le1536,\ |m|\le991$。从二元伴随矩阵的具体条目得 $0\le P_0<960\cdot10^6,\ 0\le Q_0<343\cdot10^6,\ |R_0|\le\sqrt{P_0Q_0}<574\cdot10^6$。故即使尚未检验正性，$y$ 的中心及外移也满足 $|y|<176\cdot10^6$，$c-3y$ 在有符号 32 位范围内。先测试 $\alpha,\gamma>0$ 才作行列式乘法，此时 $0<y<c/3,\ \alpha,\gamma<21\cdot10^6$；而 $|\beta|<580\cdot10^6$，故两侧乘积均小于 $3.4\cdot10^{17}$。三阶子式中所有乘积使用 64 位或更小的中间量，绝对值小于 $10^{10}$；以 32 位相乘的如 $ty$ 只在已通过正性、$y<630$ 后出现。以上界均在相应的有符号类型容量内。

## 上段实算与逐条复核

$2500<N\le25600,\ S<40$ 共 4,365 个非有理平衡首项，61,450,044 个中心内积类。九个短向量排去 12,028,823,323 个目标。保留的 183,445,269 个目标被 121,059,742 条射线段覆盖，零剩余。独立按 $c$ 优先的程序重算全部 4,365 头，逐头目标数与排除数相同。另作较小的 $2500<N\le14400,\ S<30$ 全段测试，2,246 个非有理头的 16,095,012 个候选也全部六项，且独立计数相同。[统一 40 的完整数据](../../verification/binary-third-heads/uniform40-results.json) · [独立计数](../../verification/binary-third-heads/uniform40-recount-results.json) · [统一 30 的交叉切片](../../verification/binary-third-heads/intermediate-results.json) · [独立核对](../../verification/binary-third-heads/intermediate-recount-results.json)

第二个核验器在找到每条射线时，用对应的四参数从头重建整矩阵，通过顺序主子式直接检验正定性。它遍历删行删列的子矩阵计算四个余因子，重查内容为二的幂及二进表索引，再通过 $D=AC-B^2$、$D\overline A$ 与九个向量值的范数核对两个包含端点及两侧最近的同余点。实际逐条通过两段合计 203,629,689 个见证，对应 428,622,417 个候选。两段内每头的见证流摘要与主程序均相同。[独立整矩阵及端点检查](../../verification/binary-third-heads/verify_uniform.cpp) · [两段的执行结果和文件哈希](../../verification/binary-third-heads/uniform-audit-results.json)

两个定理区间的主验证命令及独立计数入口如下。在仓库根目录运行，须以带断言的 Python 及 C++17 编译器执行。

```powershell
py -3 verification/binary-third-heads/check.py
py -3 verification/binary-third-heads/recount.py
py -3 verification/binary-third-heads/check.py --lower 2500 --upper 25600 --cap 40 --output verification/binary-third-heads/uniform40-results.json
py -3 verification/binary-third-heads/recount.py --input verification/binary-third-heads/uniform40-results.json --output verification/binary-third-heads/uniform40-recount-results.json
py -3 verification/binary-third-heads/uniform_audit.py
```
