# 用头块平方类和二进步长缩小六平方剩余区间

设 $R=\mathbb Z[\sqrt3]$，在两个实嵌入正定的整二元型中写 $A=a+2h\sqrt3,\ B=u+v\sqrt3,\ C=c+2e\sqrt3,\ D=AC-B^2$。在取得极小范数的整基中 $N(A)=\mu$，令 $Q=\sqrt\mu,\ S=\sqrt{N(D)/\mu}$。取两变量的单位平方分别平衡 $A$ 和 $H=D/A^2$，共轭后 $0\le4h\le a$。依赖第二轮已证的两个端点，即 $S\ge90,\mu>500$ 时有六行，可表示型 $\mu\le1200$ 时也有六行。Baeza、Coulangeon、Icaza、O'Ryan 的 Hermite–Humbert 常数给 $Q\le4S$。[第二轮审读](../../audits/open-directions/binary-six-final-round.md) · [实窗口](binary-six-lifts.md) · [Hermite–Humbert 常数](https://doi.org/10.1080/10586458.2001.10504674)

**定理。** 对 $1200<\mu<129600$ 的每个平衡首项，以及每个 $(u\bmod2,v\bmod2,c\bmod4,e\bmod2)$，附表给出一个整数 $k\ge0$。$S\ge k$ 时该型由六行表示；$k=0$ 对该首项与该余类的全部极小值情形成立。24,652 个首项的 788,864 组余类中，776,851 组得 $k=0$。其余 12,013 组仅涉及 801 个不同首项，$k\le40$。因此任何尚需逐项判定的七项候选必满足
$$
1200<\mu\le22200,\qquad S<40,\qquad \mu^2/16\le N(D)<33\,766\,200 .
$$
最后一个严格上界来自逐首项的 $\max\mu k^2$。完整筛查还须按表逐项覆盖 $S<k$ 的有限残区。[冻结阈值表](../../verification/binary-third-local/head-cutoffs-refined.txt) · [运行摘要](../../verification/binary-third-local/results.json)

## 对末项有约束的奇素数

仍取四列整 Gram 提升
$$
G=\begin{pmatrix}T&M\\M^\top&L\end{pmatrix},\
T=\begin{pmatrix}a-3x&h\\h&x\end{pmatrix},\
M=\begin{pmatrix}u-3z&v-t\\t&z\end{pmatrix},\
L=\begin{pmatrix}c-3y&e\\e&y\end{pmatrix}.
$$
取所有整数 $0<x<a/3$ 使 $d=x(a-3x)-h^2>0$，这是严格正定头块。令 $g_0=\gcd(a,h,x)$，$K=M^\top\operatorname{adj}(T)M$。在奇 $p\mid d$ 处固定 $z$，若 $p\nmid g_0$，则秩一头块的核生成元对 $M$ 两列的配对关于 $t$ 的斜率不同时为零，所以至多禁一个 $t\bmod p$ 即能令 $G\bmod p$ 秩至少三。若 $p\mid g_0$ 则整块为零，此时禁掉 $\det M=t^2-vt+uz-3z^2\equiv0\bmod p$ 的至多两个根。按每一个实际奇素因子分别使用对应禁类数，可有多个这样的素数。奇处模 $p$ 秩至少三便有六平方表示。[头块与奇素数的分情形证明](binary-six-lifts.md)

若 $p\nmid2d$ 且 $(d/p)=1$，则对任意 $M,L$ 给出的非退化 $G$ 都可嵌入 $I_{6,\mathbb Z_p}$。确实，当地把 $T$ 整正交分出，余块为 $L-M^\top T^{-1}M$。记双曲平面为 $H_0$，$T\perp H_0^2$ 与 $I_6$ 均幺模，维数与行列式平方类相同，故奇剩余域等价，可整提升。$H_0^2$ 表示任意整二元块 $(s_{ij})$，可取两列 $(1,s_{11}/2,0,0)$ 和 $(0,s_{12},1,s_{22}/2)$。

在其余 $p\nmid2d$ 且 $(d/p)=-1$ 处，若 $G\bmod p$ 秩至多二，则 $dL-K=0\bmod p$，特别有
$$
 p\mid P=dc-K_{11}-3K_{22},\qquad
 p\mid J=de-K_{12},\qquad y\equiv d^{-1}K_{22}\pmod p .
$$
由第二轮的实 Schur 补公式 $P+2\sqrt3J=d\gamma$，在本稿实窗口内有 $0<N\gamma\le S^2$。由于 $g_0\mid d$ 且 $g_0\mid K_{ij}$，上述前两项同可除以 $g_0$，而 $p\nmid g_0$。故需要筛的互异奇素数之积至多为
$$
 \gcd(P/g_0,J/g_0)\le \frac{\sqrt{P^2-12J^2}}{g_0}
 =\frac{d\sqrt{N\gamma}}{g_0}\le dS/g_0 .
$$
第一不等式使用两数的公因子之平方整除正整数 $(P^2-12J^2)/g_0^2$，也覆盖 $J=0$。若 $d$ 为整数平方，此步完全没有禁类。[整数算法](../../verification/binary-third-local/check.py)

## 二进步长和实中心

第二轮整数种子给出 $x,y\bmod4,\ z,t\bmod2$ 的二进可用余类。固定 $x\bmod4$ 与目标模类后，枚举 $(m_z,m_t,m_y)\in\{1,2\}^2\times\{1,2,4\}$。只有存在三个起始余数使整个笛卡尔积中每个点都有种子，才接受一组步长。另对既有例外 $(a,h,u,v,c,e)\equiv(2,1,1,1,0,0)\bmod(4,2,2,2,4,2)$ 且 $x\equiv0\bmod4$，使用第二轮 2048 行细化证明给出的 $(2,2,2)$。这组初始奇偶可以依赖全部给定系数及 $x\bmod8$，实际间隔证明对所有初始余数一致。细化证书允许某些 $G$ 在二进只先取得有理嵌入，须与其他素位的有理嵌入合用，再在全局用第二轮幺模格构造。[二进 Hensel 及附加模八类](binary-six-lifts.md) · [步长枚举](../../verification/binary-third-local/refine.py)

以第二轮的实交叉中心 $M_*=T\left(\begin{smallmatrix}b_0&b_1\\3b_1&b_0\end{smallmatrix}\right)$ 为参照，其中 $B/A=b_0+b_1\sqrt3$。记参数差 $\delta z,\delta t$，置 $\eta_\sigma=H_\sigma Q/S$。平衡给 $\eta_+\eta_-=1$，且 $2\le U=\eta_+^{-1}+\eta_-^{-1}\le4$。对于 $\gamma_\sigma=(D/A)_\sigma(1-r_\sigma)$，有
$$
 r_\sigma=\frac{Q(\delta t+\sigma\sqrt3\,\delta z)^2}{dS\eta_\sigma}.
$$
记 $V=\eta_+^{-1}-\eta_-^{-1}$。先取允许的最近 $z$，然后以 $-\sqrt3\,V\delta z/U$ 为 $\delta t$ 的新中心。若模类步长 $m_t$ 上任意 $g_t$ 个连续项必有一项通过头块筛，则
$$
 |\delta z|\le m_z/2,\qquad |\delta t+\sqrt3 V\delta z/U|\le m_tg_t/2.
$$
由 $U^2-V^2=4$，
$$
 r_++r_-=\frac{Q}{dS}\left[U(\delta t+\sqrt3V\delta z/U)^2+12\delta z^2/U\right].
$$
上界作为 $U\in[2,4]$ 的凸函数在端点取最大值。令
$$
 E=\frac{Q}{4d}\max\{2(m_tg_t)^2+6m_z^2,\ 4(m_tg_t)^2+3m_z^2\}.
$$
若末项需 $g_y$ 项保证通过奇素筛，则充分条件为
$$
 S(S-E)>(3m_y g_y)^2. \tag{1}
$$
它先保证 $r_++r_-<1$，使 $\gamma_\pm>0$，进而 $N\gamma\ge S^2(1-r_+-r_-)$。实正定的 $y$ 开区间长度 $\sqrt{N\gamma}/3$ 严格大于 $m_y g_y$，故容纳所需的连续项。计算 $g_y$ 使用上节的上界；(1) 确认正性后该上界即适用于已经固定的 $x,z,t$，不存在对提前选出的 $y$ 的依赖。各处局部条件及正定性现已同时满足。[实 Schur 区间与局部整体](binary-six-explicit-window.md)

## 覆盖积、端点和复跑

对每个具体 $x$，$g_t$ 由真实 $d$ 的全部奇素因子与各因子的一个或两个禁类直接枚举。$g_y$ 可采用前稿的覆盖积搜索，把备选素数换为本稿的新名单。对 $p\le251$ 检验勒让德符号，允许全部大于 251 的奇素数进入名单，给需要排除的集合做上包。对每个非平方 $d$ 均实际检查最迟长度 24 时已无预算内覆盖，且表中有十个 $p\ge24$ 的单点素数。$p\ge24$ 最多能覆盖一个位置，只保留其中最小的十个已足够，$7,000,000$ 的预算不容十个互异奇素数。小于 24 的素数中，递归枚举跳过该素数及用它覆盖至少两个未覆盖位置的全部选择；剩余单点用尚未选择的最小素数分别覆盖。延后原覆盖中至多新覆盖一个点的素数，不会增加这样必须单独覆盖的点数。若剩余预算只容 $b$ 个素数，尚未处理的最小 $b$ 个多点素数构成集合 $E'$，再能覆盖的位置数至多 $b+\sum_{p\in E'}\lfloor(L-1)/p\rfloor$，其中 $L$ 是待覆盖长度。程序只在该上界不足时剪枝。表中记录最小覆盖积，给定预算时第一个严格超过预算的长度便足够。所有实际预算小于上述上限，由 $Q<360,\ S<90,\ d\le Q^2/12$ 即得。[覆盖搜索的完备性](binary-six-lifts.md) · [按平方类筛素数](../../verification/binary-third-local/check.py)

实际枚举 $q=\lfloor Q\rfloor=34,\ldots,359$，$1200<a^2-12h^2<129600,\ 0\le4h\le a$。每头有 32 个余类。有理首项 $h=0$ 用三维整 Gram 区间。若 $a=4h,\ u\equiv v\bmod2$，则 $A=h(1+\sqrt3)^2$ 且 $1+\sqrt3\mid B$，除去首列因子后也可用有理首项区间。这两条只需 $S\ge3$，由 $S\ge Q/4$ 保证。[有理首项及其平方倍](binary-six-explicit-window.md)

从已证的 $S\ge90$ 起步，依次处理 $[b-5,b)$，取 $b=90,85,\ldots,5$。本带以 $\lfloor db/g_0\rfloor$ 作为末项素积预算，以 $q+1$ 代 $E$ 分子中的 $Q$。写所得上界 $E'=n/l$，$T_0=3m_yg_y$，严格保证 (1) 的一个整数起点为
$$
 1+\left\lfloor\frac{n+\sqrt{n^2+4l^2T_0^2}}{2l}\right\rfloor.
$$
开根取整由整数平方根完成。若 $l(\mu-16T_0^2)>0$ 且其平方严格大于 $16n^2\mu$，则直接在 $S=Q/4$ 已通过 (1)。对于每个模类，取全部可用的 $x$ 与步长中的最佳值。只有新带的已证部分能与既有区间相接才降低阈值；若已覆盖本带且下端不大于 $q/4$，即可标 0。由逐带归纳可见，各 $k$ 保证的是整个 $S\ge k$，包括整数端点。

冻结表每行给 $a,h$ 和 32 个十进制阈值，依零起下标
$$
 16(u\bmod2)+8(v\bmod2)+2(c\bmod4)+(e\bmod2).
$$
共轭不改变这些二进信息。表采用极小首项的假设，尤其阈值 0 可以使用 $S\ge Q/4$。初版单步长表仅保留为过程证据。精化表可由仓库根目录的一条命令从源码重新生成。

~~~powershell
py -3 -B verification/binary-third-local/refine.py
~~~

该入口重新计算二进种子并调用此前的实首项及模类算法，无须先生成初版表。冻结精表的 SHA-256 为 49494e5eea6cd9009b893eabda157846e843efe13681ec7c114b2e4f97636626。[精化入口](../../verification/binary-third-local/refine.py) · [结果摘要](../../verification/binary-third-local/results.json)

## 独立检查

独立程序从 $1\le a<720,\ 0\le4h\le a$ 直接重建所有 24,652 个首项，逐行检查冻结表，重新计算剩余 801 头、12,013 组及两个范数上界。对实际出现的 10,799 种正 $d$，另外的 C++ 搜索逐一分配每个小于区间长度的非剩余奇素数，可跳过或覆盖它的任一有效类，包括只击中单点的类；到叶结点才用大素数分别覆盖余点。它对所用的 80,068 个非平方行列式覆盖积逐个证明原界不超过其算出的最小值，未用主程序的覆盖点数剪枝。对 5,129 种实际头块素因子配置，另一种检查把一个禁类平移为零，枚举每个双禁素数的第二个非零类，在两个完整周期内逐点求最长禁段。所得 $g_t$ 全与主程序相同。命令如下，需本机的 C++17 编译器。[审读入口](../../verification/binary-third-local/audit.py) · [独立覆盖实现](../../verification/binary-third-local/gap_audit.cpp) · [实际结果](../../verification/binary-third-local/audit-results.json)

~~~powershell
py -3 -B verification/binary-third-local/audit.py
~~~

另从冻结表中读出每个 $k$，按 $S$ 带从小到大复核全部重叠区间。设 $W=\max\{2(m_t g_t)^2+6m_z^2,4(m_t g_t)^2+3m_z^2\}$，则 $E=QW/(4d)$。在 $S_0=\max\{k,b-5,Q/4\}<b$ 的每个带上，直接重新选 $x$ 与步长使不等式在 $S_0$ 严格成立。若 $S_0=Q/4$，只需 $d(\mu-16T_0^2)>\mu W$；若 $S_0$ 是整数，检查 $4d(S_0^2-T_0^2)>0$ 及其平方严格大于 $\mu(W S_0)^2$。这次使用真实 $Q$，没有复用向下拼带的程序或整数起点公式。实际核对 4,947,327 个带与余类组合，全部通过。[逆向逐端点程序](../../verification/binary-third-local/bands.py) · [端点结果](../../verification/binary-third-local/band-results.json)

组合证明的有限段使用冻结表中的每个单独 $k$，而不仅使用全局截止 40；完整残区的独立核验已另行保存。[有限段证书](../../verification/binary-third-cover/results.json) · [逐射线证书复算](../../verification/binary-third-cover/replay-results.json)
