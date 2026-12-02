# 包含 √3 的全实双二次数域整数环的平方和：V1 与 V2 的整合证明

版本：V1+V2 整理定稿，2026-09-09。

本稿把两个版本合为一条可逐步检查的数学证明，保留 V1 的较强同余分支，并补齐原稿省略的分类、换基和范数步骤。这里的“定稿”指当前论证的完整整理；尚未经过外部同行评审或完整 Lean 验证。原始材料及旧版本另行保留。

## 1. 定义、主要结论与文献依赖

对交换环 $`S`$，记

$$
\Sigma S^2=\left\{\sum_{i=1}^m x_i^2:m\ge0,\ x_i\in S\right\}.
$$

若 $`\alpha\in\Sigma S^2`$，其平方和长度 $`\ell_S(\alpha)`$ 是表示 $`\alpha`$ 所需的最少平方项数。令

$$
P(S)=\sup_{\alpha\in\Sigma S^2}\ell_S(\alpha).
$$

以下始终研究整数环的 $`P`$，而非数域本身的 $`P`$。置

$$
r=\sqrt3,\qquad L=\mathbb Q(r),\qquad R=\mathbb Z[r]=\mathcal O_L.
$$

设 $`s>1`$ 为平方自由正整数且 $`3\nmid s`$，记

$$
K_s=\mathbb Q(r,\sqrt s),\qquad \mathcal O_s=\mathcal O_{K_s}.
$$

这里 $`[K_s:L]=2`$，且 $`K_s`$ 为全实数域。

**定理 A（V2：统一下界）。** 对所有上述参数，若 $`s\ge10000`$，则存在明确构造的 $`\alpha_s\in\mathcal O_s`$ 满足

$$
\ell_{\mathcal O_s}(\alpha_s)=6.
$$

特别地，$`P(\mathcal O_s)\ge6`$。构造见第 5 节，证明见第 2—6 节。

**定理 B（V1：同余分支的较强阈值）。** 设 $`s>1`$ 平方自由且 $`3\nmid s`$。若 $`s\equiv1\pmod4`$ 且 $`s>1089`$，取小于 $`\sqrt s`$ 的最大奇数 $`n`$，置 $`t=(n+\sqrt s)/2`$。则第 2 节定义的二元型满足

$$
\ell_{\mathcal O_s}\bigl(F(1,t)\bigr)=6,
\qquad P(\mathcal O_s)\ge6.
$$

证明见第 7 节。阈值 1089 不声称最优。

**推论 C（结合文献的小参数结果）。** 若 $`s\equiv1\pmod4`$ 且 $`s\ge17`$，则 $`P(\mathcal O_s)\ge6`$。这里仍保留平方自由和 $`3\nmid s`$ 两项假设。

**定理 D（KRS 猜想 1.6(1)）。** 不含 $`\sqrt2`$ 和 $`\sqrt5`$ 的全实双二次数域 $`K`$，除有限多个同构类之外，都满足

$$
P(\mathcal O_K)\ge6.
$$

本稿对新增论证给出完整推导，并明确使用以下已有结果：

- 实二次域的整数环公式，以及双二次数域的标准整基公式；后一公式在 [KRS, §2.1] 与 [D, §1] 中列出。第 3 节写出本稿所用的具体整基及换基。
- [D, Proposition 3.10] 的 $`s\equiv1\pmod4`$、$`17\le s<15000`$ 下界，用于推论 C。
- [D, Theorem 2.1]：全实双二次数域若不含 $`\sqrt2,\sqrt3,\sqrt5`$，则 $`P(\mathcal O_K)\ge6`$，至多例外为 $`\mathbb Q(\sqrt6,\sqrt{14})`$。用于定理 D。

后两条作为已发表定理引用，本稿不重证它们的全部证明和计算。定理 A、B 的无限参数论证不依赖小参数枚举。

## 2. 固定二元型：六平方恒等式与五平方障碍

令

$$
A=7+2r,\qquad B=5+r,\qquad C=10+2r=2B,
$$

$$
F(X,Y)=AX^2+2BXY+CY^2.
$$

直接展开得到

$$
\begin{aligned}
F(X,Y)={}&X^2+Y^2+Y^2+(X+Y)^2\\
&+\bigl((1+r)(X+Y)\bigr)^2+(X-rY)^2.
\end{aligned}
\tag{2.1}
$$

这个六平方构造来自 [D, Proposition 3.10] 的候选；本稿把它组织为固定二元型使用，不将原候选归为本稿首次发现。

**引理 2.1（固定 Gram 障碍）。** 不存在 $`a_i,b_i\in R`$，$`1\le i\le5`$，同时满足

$$
\sum_{i=1}^5a_i^2=A,\qquad
\sum_{i=1}^5a_ib_i=B,\qquad
\sum_{i=1}^5b_i^2=C.
\tag{2.2}
$$

因此 $`F`$ 是六个、但不是至多五个 $`R`$ 系数线性型的平方和。

**证明。** 假设 (2.2) 成立。写 $`a_i=p_i+q_i r`$，其中 $`p_i,q_i\in\mathbb Z`$。比较常数和 $`r`$ 系数得

$$
\sum p_i^2+3\sum q_i^2=7,\qquad \sum p_iq_i=1.
\tag{2.3}
$$

所以 $`\sum q_i^2\in\{1,2\}`$。我们可以同时置换各对 $`(a_i,b_i)`$，并同时把任意一对改为 $`(-a_i,-b_i)`$；这些操作保持 (2.2)。

当 $`\sum q_i^2=1`$ 时，唯一非零的 $`q_i`$ 为 $`\pm1`$，该处的 $`p_i`$ 由点积条件确定为同号的 $`\pm1`$。其余 $`p_i`$ 的平方和为 3，因此是三个 $`\pm1`$ 和一个 0。上述操作将 $`a`$ 化为

$$
a=(1+r,1,1,1,0).
\tag{2.4}
$$

当 $`\sum q_i^2=2`$ 时，恰有两个非零的 $`q_i`$，均为 $`\pm1`$，而 $`\sum p_i^2=1`$。点积为 1 强迫唯一非零的 $`p_i`$ 与某个非零 $`q_i`$ 同位置、同符号。于是可化为

$$
a=(1+r,r,0,0,0).
\tag{2.5}
$$

再写 $`b_i=u_i+v_i r`$。由最后一条 Gram 方程，

$$
\sum u_i^2+3\sum v_i^2=10,\qquad \sum u_iv_i=1.
\tag{2.6}
$$

记 $`m=\sum v_i^2`$。则 $`m\in\{1,2,3\}`$，且每个 $`v_i\in\{-1,0,1\}`$。

**情形一：$`a`$ 为 (2.4)。** 交叉方程 $`\sum a_ib_i=B`$ 等价于

$$
u_1+u_2+u_3+u_4+3v_1=5,
\qquad
u_1+v_1+v_2+v_3+v_4=1.
\tag{2.7}
$$

若 $`m=3`$，则 $`\sum u_i^2=1`$。因此 $`u_1+\cdots+u_4\le1`$，而 $`3v_1\le3`$，第一条等式左侧至多为 4，矛盾。

若 $`m=2`$，则 $`\sum u_i^2=4`$。若 $`u`$ 只有一个非零项 $`\pm2`$，则 $`\sum u_iv_i`$ 为偶数，违反 (2.6)。因此 $`u`$ 恰有四项 $`\pm1`$ 和一项 0。由 (2.7) 第一式及 $`|u_1+\cdots+u_4|\le4`$，必有

$$
v_1=1,\qquad u_1+\cdots+u_4=2.
$$

若 $`u_5\ne0`$，前四个 $`u_i`$ 中恰有三个 $`\pm1`$，其和为奇数，不可能等于 2。因此 $`u_5=0`$，前四项均为 $`\pm1`$。若 $`v`$ 的另一个非零项在第五位，(2.7) 第二式给出 $`u_1=0`$，矛盾；若在前四位，$`\sum u_iv_i`$ 就是两个 $`\pm1`$ 的和，仍不可能等于 1。

若 $`m=1`$，则 $`\sum u_i^2=7`$。若 $`v_1\ne0`$，(2.6) 给出 $`u_1=v_1=\pm1`$，而 (2.7) 第二式左侧为 $`\pm2`$，矛盾。故 $`v_1=0`$，第一式给出 $`u_1+\cdots+u_4=5`$。由柯西不等式和整数性，

$$
\sum_{i=1}^4u_i^2\ge\left\lceil\frac{25}{4}\right\rceil=7.
$$

总平方和恰为 7，故 $`u_5=0`$，并且

$$
\sum_{i=1}^4(u_i-1)^2=7-2\cdot5+4=1.
$$

四个 $`u_i-1`$ 的和为 1，因此它们恰为一个 1 和三个 0。前四项 $`u_i`$ 是 $`(2,1,1,1)`$ 的排列。再由 $`\sum u_iv_i=1`$，唯一非零的 $`v_i`$ 必在前四位且等于 1。于是 (2.7) 第二式左侧为 $`u_1+1\ge2`$，矛盾。

**情形二：$`a`$ 为 (2.5)。** 此时交叉方程为

$$
u_1+3v_1+3v_2=5,\qquad u_1+v_1+u_2=1.
\tag{2.8}
$$

置 $`h=v_1+v_2\in\{-2,-1,0,1,2\}`$。由于 $`u_1=5-3h`$ 且 $`u_1^2\le10`$，只能有 $`h=1`$ 或 $`h=2`$。再代入第二式，所有可能恰为

$$
\begin{array}{c|c|c}
(v_1,v_2)&(u_1,u_2)&u_1^2+u_2^2+3v_1^2+3v_2^2\\\hline
(1,0)&(2,-2)&11\\
(0,1)&(2,-1)&8\\
(1,1)&(-1,1)&8
\end{array}
$$

第一行超过 (2.6) 的总值 10，不可能。后两行只剩 2 的平方预算，故 $`v_3=v_4=v_5=0`$；这时 $`\sum u_iv_i`$ 分别等于 $`-1`$ 和 0，均非 1，矛盾。

两种标准形全部排除。少于五项的表示可添零补足五项，故引理得证。$`\square`$

## 3. 三种完整相对整基

**引理 3.1。** 定义

$$
\eta=\begin{cases}
\dfrac{1+\sqrt s}{2},&s\equiv1\pmod4,\\[4pt]
\dfrac{r+\sqrt s}{2},&s\equiv3\pmod4,\\[4pt]
\dfrac{(1+r)\sqrt s}{2},&s\equiv2\pmod4.
\end{cases}
\tag{3.1}
$$

则 $`\mathcal O_s=R\oplus R\eta`$。

**证明。** 对本稿的平方自由、$`3\nmid s`$ 参数，标准双二次整基公式给出以下 $`\mathbb Z`$ 基，参见 [KRS, §2.1] 或 [D, §1]：

$$
\begin{array}{c|l}
s\bmod4&\mathcal O_s\text{ 的一个标准整基}\\\hline
1&1,\ r,\ (1+\sqrt s)/2,\ (r+\sqrt{3s})/2\\
3&1,\ r,\ (r+\sqrt s)/2,\ (1+\sqrt{3s})/2\\
2&1,\ r,\ \sqrt s,\ (\sqrt s+\sqrt{3s})/2
\end{array}
\tag{3.2}
$$

在第一行，后两项恰为 $`\eta,r\eta`$。在第二行，

$$
r\eta=\frac{3+\sqrt{3s}}2=1+\frac{1+\sqrt{3s}}2.
$$

所以把最后一项加上第一项，就得到 $`(1,r,\eta,r\eta)`$，这是整数可逆换基。在第三行，$`\eta`$ 是原第四项，且

$$
r\eta-\eta=\sqrt s.
$$

从原最后两项 $`(\sqrt s,\eta)`$ 到 $`(\eta,r\eta)`$ 的换基矩阵为

$$
\begin{pmatrix}0&1\\1&1\end{pmatrix},
\qquad\det=-1.
$$

因此三种情形中 $`(1,r,\eta,r\eta)`$ 都是整个整数环的 $`\mathbb Z`$ 基，结论成立。$`\square`$

为后续系数比较，直接计算有

$$
\eta^2=\tau\eta+\kappa,
\qquad
(\tau,\kappa)=\begin{cases}
(1,(s-1)/4),&s\equiv1\pmod4,\\
(r,(s-3)/4),&s\equiv3\pmod4,\\
(0,s+(s/2)r),&s\equiv2\pmod4.
\end{cases}
\tag{3.3}
$$

各系数都属于 $`R`$。任取 $`u\in R`$，令 $`\theta=\eta+u`$。则

$$
\mathcal O_s=R\oplus R\theta,
\qquad
\theta^2=T\theta+k,
\tag{3.4}
$$

其中

$$
T=\tau+2u,\qquad k=\kappa-\tau u-u^2\in R.
\tag{3.5}
$$

这里不要求 $`k`$ 为正；第 7 节的 V1 证明才会使用其特殊生成元所给的正整数 $`k`$。

## 4. 有界共轭下的特化估计与 Gram 恢复

记 $`L`$ 的两个实嵌入为 $`\sigma_\pm(r)=\pm r`$，并用 $`D_\pm=\sigma_\pm(D)`$ 表示 $`D\in L`$ 的两个像。对第 2 节的 $`A,B,C`$，两个嵌入下均有 $`A_\pm,B_\pm,C_\pm>0`$。

**引理 4.1（特化估计）。** 设 $`\mathcal O_s=R\oplus R\theta`$。在 $`\sigma\in\{\sigma_+,\sigma_-\}`$ 的两个实延拓下，将 $`\theta`$ 的像按大小写成

$$
c_\sigma-d_\sigma,\qquad c_\sigma+d_\sigma,
\qquad d_\sigma>0.
$$

若 $`|c_\sigma-d_\sigma|\le H`$，其中 $`H\ge0`$，则任意有限平方和表示

$$
F(1,\theta)=\sum_{i=1}^m(a_i+b_i\theta)^2,
\qquad a_i,b_i\in R,
\tag{4.1}
$$

的系数

$$
U=\sum a_i^2,\quad W=\sum a_ib_i,\quad V=\sum b_i^2,
\quad \Delta=V-C
$$

满足

$$
|\Delta_\sigma|\le
\frac{|B_\sigma|+\sqrt{A_\sigma C_\sigma}+2HC_\sigma}{d_\sigma}
+\frac{(\sqrt{A_\sigma}+H\sqrt{C_\sigma})^2}{d_\sigma^2}.
\tag{4.2}
$$

**证明。** 固定 $`\sigma`$，下文的 $`A,B,C,a_i,b_i`$ 暂表示其在此嵌入下的实数像。令 $`z=c-d`$，并在 $`\mathbb R^m`$ 中置

$$
y=(a_i+zb_i)_{i=1}^m,\qquad b=(b_i)_{i=1}^m.
$$

所有向量范数均为欧氏范数。将 (4.1) 分别置于两个实延拓下得到

$$
\|y\|^2=F(1,z),\qquad \|y+2db\|^2=F(1,z+2d).
\tag{4.3}
$$

另一方面，由 (2.1) 存在实六维向量 $`a^0,b^0`$，满足

$$
F(1,x)=\|a^0+xb^0\|^2,\qquad
\|a^0\|^2=A,\quad\|b^0\|^2=C.
$$

三角不等式给出

$$
\sqrt{F(1,x)}\le\sqrt A+|x|\sqrt C.
$$

置 $`M=\sqrt A+H\sqrt C`$。因为 $`|z|\le H`$，从 (4.3) 得

$$
\|y\|\le M,\qquad \|y+2db\|\le M+2d\sqrt C.
$$

再次使用三角不等式，

$$
2d\|b\|\le\|y+2db\|+\|y\|
\le2d\sqrt C+2M,
$$

所以

$$
\|b\|\le\sqrt C+\frac Md.
\tag{4.4}
$$

两条 (4.3) 相减。分别展开右侧二次多项式与左侧平方范数，有

$$
F(1,z+2d)-F(1,z)=4d(B+Cz+dC),
$$

$$
\|y+2db\|^2-\|y\|^2
=4d\langle y,b\rangle+4d^2V.
$$

因此

$$
d\Delta=B+Cz-\langle y,b\rangle.
\tag{4.5}
$$

由柯西不等式、$`|z|\le H`$ 和 (4.4)，

$$
\begin{aligned}
d|\Delta|
&\le |B|+HC+\|y\|\|b\|\\
&\le |B|+HC+M\left(\sqrt C+\frac Md\right)\\
&=|B|+\sqrt{AC}+2HC+\frac{M^2}{d}.
\end{aligned}
$$

除以 $`d>0`$ 即得 (4.2)。整个估计与表示项数 $`m`$ 无关。$`\square`$

**引理 4.2（范数迫使 Gram 恢复）。** 在引理 4.1 的情形，记 $`E_\sigma`$ 为 (4.2) 的右端。它只依赖 $`A,B,C,H,d_\sigma`$，与所选平方和表示无关。若 $`E_+E_-<1`$，则每个表示 (4.1) 都满足

$$
U=A,\qquad W=B,\qquad V=C.
\tag{4.6}
$$

因而 $`\ell_{\mathcal O_s}(F(1,\theta))=6`$。

**证明。** $`\Delta\in R`$，故可写为 $`p+qr`$，其中 $`p,q\in\mathbb Z`$。两个实嵌入之积为二次子域范数

$$
N_{L/\mathbb Q}(\Delta)=\Delta_+\Delta_-=p^2-3q^2\in\mathbb Z.
$$

假设给出 $`|N_{L/\mathbb Q}(\Delta)|<1`$，所以该范数为 0。若 $`q\ne0`$，则 $`(p/q)^2=3`$，与 $`\sqrt3\notin\mathbb Q`$ 矛盾；故 $`q=p=0`$，即 $`\Delta=0`$ 和 $`V=C`$。

由完整相对整基 $`\mathcal O_s=R\oplus R\theta`$ 及整数环的乘法封闭性，存在 $`T,k\in R`$ 使 $`\theta^2=T\theta+k`$。在基 $`(1,\theta)`$ 中比较 (4.1) 与 $`A+2B\theta+C\theta^2`$ 的系数，得到

$$
U+kV=A+kC,\qquad 2W+TV=2B+TC.
\tag{4.7}
$$

代入 $`V=C`$，得 $`U=A`$ 及 $`2(W-B)=0`$。由于 $`R`$ 嵌入特征为 0 的域 $`L`$，它没有非零的加法 2 扭元，故 $`W=B`$。

若 $`F(1,\theta)`$ 有至多五项表示，由完整相对整基，每个被平方元素可唯一写为 $`a_i+b_i\theta`$。添零补足五项后，(4.6) 与引理 2.1 矛盾。因此长度至少为 6，而 (2.1) 给出六项表示，所以长度恰为 6。$`\square`$

## 5. 平移生成元，同时控制两个基础嵌入

记 $`\operatorname{rnd}(x)`$ 为距实数 $`x`$ 最近的一个整数；若有两个，任选其一。我们只使用

$$
|\operatorname{rnd}(x)-x|\le\frac12.
\tag{5.1}
$$

置 $`x=\sqrt s`$。下面分别给出 $`\theta_s`$，并验证引理 4.1 可统一取 $`H=3/2`$。

**(i) $`s\equiv1\pmod4`$。** 取距离 $`x`$ 最近的奇数 $`n_*`$，令

$$
\theta_s=\frac{n_*+\sqrt s}{2}
=\eta+\frac{n_*-1}{2}.
\tag{5.2}
$$

因为 $`|n_*-x|\le1`$，在两个基础嵌入中均有

$$
c_+=c_-=\frac{n_*}{2},\qquad d_+=d_-=\frac{x}{2},
\qquad |c_\pm-d_\pm|\le\frac12.
$$

这里的最近奇数 $`n_*`$ 与第 7 节 V1 中“向下取最大奇数”的 $`n`$ 不要求相同。

**(ii) $`s\equiv3\pmod4`$。** 令

$$
a=\operatorname{rnd}(x/2),\qquad
\theta_s=a+\frac{r+\sqrt s}{2}=a+\eta.
\tag{5.3}
$$

则

$$
c_\pm=a\pm\frac r2,\qquad d_+=d_-=\frac x2,
$$

且

$$
|c_\pm-d_\pm|
\le\left|a-\frac x2\right|+\frac r2
\le\frac{1+r}{2}<\frac32.
\tag{5.4}
$$

**(iii) $`s\equiv2\pmod4`$。** 令

$$
a=\operatorname{rnd}\left(\frac{\sqrt{3s}}2\right),\qquad
b=\operatorname{rnd}\left(\frac{\sqrt{3s}}6\right),
$$

$$
\theta_s=a+br+\frac{(1+r)\sqrt s}{2}=a+br+\eta.
\tag{5.5}
$$

此时两个中心和正半间距为

$$
c_\pm=a\pm br,\qquad
d_+=\frac{1+r}{2}x,\qquad d_-=\frac{r-1}{2}x.
\tag{5.6}
$$

在负基础嵌入中，$`1-r<0`$，因此把两个相对实根重新按大小写为 $`c_--d_-`$ 和 $`c_-+d_-`$，使 $`d_->0`$。注意

$$
d_\pm=\frac{\sqrt{3s}}2\ \pm\ r\frac{\sqrt{3s}}6.
$$

故

$$
\begin{aligned}
|c_\pm-d_\pm|
&\le\left|a-\frac{\sqrt{3s}}2\right|
+r\left|b-\frac{\sqrt{3s}}6\right|\\
&\le\frac{1+r}{2}<\frac32.
\end{aligned}
\tag{5.7}
$$

三类 $`\theta_s`$ 都是第 3 节 $`\eta`$ 加上 $`R`$ 的元素。因此 $`\mathcal O_s=R\oplus R\theta_s`$，且全部满足引理 4.1 的条件，统一取 $`H=3/2`$。定义定理 A 的见证为

$$
\begin{aligned}
\alpha_s=F(1,\theta_s)={}&1^2+\theta_s^2+\theta_s^2+(1+\theta_s)^2\\
&+\bigl((1+r)(1+\theta_s)\bigr)^2+(1-r\theta_s)^2.
\end{aligned}
\tag{5.8}
$$

式中六个被平方元素都属于整个整数环 $`\mathcal O_s`$。

## 6. 统一阈值：定理 A 的证明

假设 $`s\ge10000`$，所以 $`x=\sqrt s\ge100`$。任取 $`\alpha_s`$ 的有限平方和表示，按第 4 节定义 $`\Delta`$。

由于 $`3/2<r<2`$，有

$$
0<A_+<11,\quad0<B_+<7,\quad0<C_+<14,
$$

$$
0<A_-<4,\quad0<B_-<4,\quad0<C_-<7.
$$

于是

$$
\sqrt{A_+}<4,\quad\sqrt{C_+}<4,
\qquad\sqrt{A_-}<2,\quad\sqrt{C_-}<3.
$$

在 (4.2) 中取 $`H=3/2`$。正嵌入下一阶分子严格小于 $`7+16+42=65`$，二阶分子严格小于 $`(4+6)^2=100`$。负嵌入下一阶分子严格小于 $`4+6+21=31`$，二阶分子严格小于 $`(2+9/2)^2=169/4<43`$。故

$$
|\Delta_+|<\frac{65}{d_+}+\frac{100}{d_+^2},\qquad
|\Delta_-|<\frac{31}{d_-}+\frac{43}{d_-^2}.
\tag{6.1}
$$

若 $`s`$ 为奇数，由第 5 节 $`d_+=d_-=x/2`$，得到

$$
\begin{aligned}
|N_{L/\mathbb Q}(\Delta)|
&<\left(\frac{130}{x}+\frac{400}{x^2}\right)
\left(\frac{62}{x}+\frac{172}{x^2}\right)\\
&\le\left(\frac{130}{100}+\frac{400}{10000}\right)
\left(\frac{62}{100}+\frac{172}{10000}\right)\\
&=\frac{106731}{125000}<1.
\end{aligned}
\tag{6.2}
$$

若 $`s`$ 为偶数，$`r>5/3`$ 给出 $`d_+>x`$ 和 $`d_->x/3`$。因此

$$
\begin{aligned}
|N_{L/\mathbb Q}(\Delta)|
&<\left(\frac{65}{x}+\frac{100}{x^2}\right)
\left(\frac{93}{x}+\frac{387}{x^2}\right)\\
&\le\left(\frac{65}{100}+\frac{100}{10000}\right)
\left(\frac{93}{100}+\frac{387}{10000}\right)\\
&=\frac{319671}{500000}<1.
\end{aligned}
\tag{6.3}
$$

第二行不等式只使用 $`x\ge100`$ 以及各系数为正；所有端点比较均为精确有理数运算。

两种情形都满足引理 4.2，故每个表示恢复 $`U=A,W=B,V=C`$。引理 2.1 排除五平方，(5.8) 给出六平方。因此 $`\ell_{\mathcal O_s}(\alpha_s)=6`$，定理 A 得证。$`\square`$

## 7. 同余分支的较强阈值：定理 B 的证明

现在额外假设 $`s\equiv1\pmod4`$ 且 $`s>1089`$。令 $`n`$ 为小于 $`\sqrt s`$ 的最大奇数，并置

$$
t=\frac{n+\sqrt s}{2},\qquad k=\frac{s-n^2}{4}.
\tag{7.1}
$$

因为 $`s`$ 平方自由且 $`s>1`$，它不是完全平方。于是

$$
n^2<s<(n+2)^2.
$$

又因 $`s\equiv n^2\equiv1\pmod4`$，$`k\in\mathbb Z`$。由严格不等式和整数性可得

$$
1\le k\le n,
\qquad t^2=nt+k,
\qquad\mathcal O_s=R\oplus Rt.
\tag{7.2}
$$

最后一式来自第 3 节，因为 $`t=\eta+(n-1)/2`$。

假设 $`F(1,t)`$ 有至多五项表示，添零后写为

$$
F(1,t)=\sum_{i=1}^5(a_i+b_it)^2,
\qquad a_i,b_i\in R.
$$

仍记 $`U=\sum a_i^2`$、$`V=\sum b_i^2`$、$`W=\sum a_ib_i`$、$`\Delta=V-C`$。利用 $`2B=C`$ 和 (7.2)，比较系数得到

$$
U+kV=A+kC,\qquad 2W+nV=(n+1)C.
\tag{7.3}
$$

特别地，

$$
n\Delta=C-2W=2(B-W).
\tag{7.4}
$$

对每个基础实嵌入，$`U_\sigma,V_\sigma\ge0`$，柯西不等式及 $`k>0`$ 给出

$$
2|W_\sigma|\le2\sqrt{U_\sigma V_\sigma}
\le\frac{U_\sigma+kV_\sigma}{\sqrt k}
=\frac{A_\sigma+kC_\sigma}{\sqrt k}.
\tag{7.5}
$$

其中第二个不等式等价于 $`(\sqrt{U_\sigma}-\sqrt{kV_\sigma})^2\ge0`$。由 (7.4)、$`C_\sigma>0`$，

$$
n|\Delta_\sigma|
\le C_\sigma+2|W_\sigma|
\le(1+\sqrt k)C_\sigma+\frac{A_\sigma}{\sqrt k}.
\tag{7.6}
$$

两嵌入的右端均为正。相乘，并使用

$$
N_{L/\mathbb Q}(C)=88,\quad N_{L/\mathbb Q}(A)=37,
\quad A_+C_-+A_-C_+=116,
$$

可得

$$
\begin{aligned}
n^2|N_{L/\mathbb Q}(\Delta)|
&\le88(1+\sqrt k)^2
+116\frac{1+\sqrt k}{\sqrt k}+\frac{37}{k}\\
&=88k+176\sqrt k+204+\frac{116}{\sqrt k}+\frac{37}{k}\\
&\le88n+176\sqrt n+357.
\end{aligned}
\tag{7.7}
$$

最后一步仅使用 $`1\le k\le n`$。

现在利用 V1 的奇偶性加强。写 $`\Delta=p+qr`$ 及 $`B-W=e+fr`$，其中系数全为整数。由 (7.4)，$`np=2e`$、$`nq=2f`$。因为 $`n`$ 为奇数，$`p,q`$ 都是偶数，故

$$
\Delta\in2R,\qquad N_{L/\mathbb Q}(\Delta)\in4\mathbb Z.
\tag{7.8}
$$

这里仅使用整数系数的奇偶性，无需任何唯一分解性质。

由 $`s>33^2`$，小于 $`\sqrt s`$ 的最大奇数满足 $`n\ge33`$。因此 $`4n\ge132>121`$，从而 $`\sqrt n\le2n/11`$。于是 (7.7) 给出

$$
n^2|N_{L/\mathbb Q}(\Delta)|\le120n+357<4n^2,
\tag{7.9}
$$

严格性可直接由

$$
4n^2-120n-357=n(4n-120)-357
\ge33\cdot12-357=39>0
$$

验证。所以 $`|N_{L/\mathbb Q}(\Delta)|<4`$。结合 (7.8)，只能有范数为 0，故 $`\Delta=0`$。

代回 (7.3)，得到 $`U=A,V=C,W=C/2=B`$，与引理 2.1 矛盾。因此 $`F(1,t)`$ 无五平方表示，而 (2.1) 给出六平方表示。定理 B 得证。$`\square`$

作为历史阈值的核对，若不使用 (7.8)，当 $`n\ge121`$ 时由 $`\sqrt n\le n/11`$ 得

$$
88n+176\sqrt n+357\le104n+357<n^2,
$$

其中 $`n^2-104n-357\ge121\cdot17-357>0`$。这恢复 V1 最初的 $`s>14641`$ 阈值。奇偶性把本稿所用充分阈值改进为 $`s>1089`$。

## 8. 文献拼接及原猜想第 (1) 项

**推论 C 的证明。** [D, Proposition 3.10] 已给出 $`s\equiv1\pmod4`$、$`17\le s<15000`$ 时的 $`P(\mathcal O_s)\ge6`$。定理 B 处理全部 $`s>1089`$。两区间覆盖该同余分支的所有 $`s\ge17`$，所以推论成立。也可以使用定理 A 的 $`s\ge10000`$ 与该文献区间拼接。

拼接的是数域不变量 $`P(\mathcal O_s)`$ 的下界。文献在 $`s=29`$ 采用不同见证，因此不据此断言第 5 节或第 7 节的同一个见证对所有小参数都长为六。$`\square`$

**定理 D 的证明。** 设 $`K`$ 为不含 $`\sqrt2,\sqrt5`$ 的全实双二次数域。

若 $`K`$ 不含 $`\sqrt3`$，则由 [D, Theorem 2.1]，除了至多 $`K=\mathbb Q(\sqrt6,\sqrt{14})`$ 之外，均有 $`P(\mathcal O_K)\ge6`$。

若 $`K`$ 含 $`\sqrt3`$，则取其另一个二次子域 $`\mathbb Q(\sqrt d)`$，其中 $`d>1`$ 平方自由且 $`d\ne3`$。全实性保证可以取 $`d>0`$。令

$$
s=\begin{cases}d,&3\nmid d,\\d/3,&3\mid d.\end{cases}
$$

则 $`s>1`$ 平方自由，$`3\nmid s`$，且

$$
K=\mathbb Q(\sqrt3,\sqrt s)=K_s.
$$

当 $`3\mid d`$ 时，等式来自 $`\sqrt d=\sqrt3\sqrt{d/3}`$。这类数域的三个二次子域为

$$
\mathbb Q(\sqrt3),\qquad\mathbb Q(\sqrt s),\qquad\mathbb Q(\sqrt{3s}).
$$

因此规范参数 $`s`$ 唯一；特别地，$`K_s`$ 含 $`\sqrt2`$ 或 $`\sqrt5`$ 当且仅当 $`s=2`$ 或 $`s=5`$。

当 $`s\ge10000`$ 时应用定理 A；当 $`s\equiv1\pmod4`$ 且 $`s\ge17`$ 时还可应用推论 C。于是所有尚未由这些结果覆盖的数域都属于以下明确的有限集合：

$$
\begin{aligned}
\mathcal E={}&\{\mathbb Q(\sqrt6,\sqrt{14})\}\\
&\cup\bigl\{K_s:2\le s<10000,\ s\text{ 平方自由},\ 3\nmid s,\ s\notin\{2,5\},\\
&\hspace{80pt}s\not\equiv1\pmod4\ \text{或}\ s<17\bigr\}.
\end{aligned}
\tag{8.1}
$$

该集合只作为可能例外的上包络，不声称其中每个数域都违反下界。有限多个整数参数只能给出有限多个数域同构类。因此除有限例外外 $`P(\mathcal O_K)\ge6`$，这正是 [KRS, Conjecture 1.6(1)] 的陈述。$`\square`$

## 9. 证明范围与核验记录

上述证明的结论为：定理 A、B 构造的特定元素长度恰为六，相应整数环的 $`P`$ 至少为六；引用列明的文献结果后，得到推论 C 和 KRS 第 (1) 项。它没有给出所有这些整数环的 $`P\le6`$，也没有确定最小例外名单。

第 2 节的有限障碍已由手工穷尽分类证明，第 4—7 节则直接处理无限参数。独立程序的有限核验是辅助证据，不是这些证明的前提。已有实际运行记录包括：400×1840 个有序 Gram 配对的目标匹配数为 0；对 $`2\le s\le20000`$ 的全部 9119 个合格参数核查取整和换基等算术；精确复算 (6.2)、(6.3) 的有理端点。程序没有逐域证明这 9119 个数域的标量五平方不可能。

本整理稿接受了三项分工数学复核：固定 Gram 障碍、V1 范数加强、整基与全局推论；主审另逐步重算 V2 特化恒等式与估计。复核属于同一模型体系的 AI 审读，尚不等同于外部数学专家评审或 Lean 完整证明。旧稿所称缺失脚本的历史运行不被此稿重新认证。

## 参考文献

[D] Daniel Dombek, *On biquadratic fields: when 5 squares are not enough*, Periodica Mathematica Hungarica **93** (2026), 50–63. [正式发表版及全文](https://link.springer.com/article/10.1007/s10998-026-00720-1)，DOI: 10.1007/s10998-026-00720-1。本稿使用正式版编号：§1 的整基，Theorem 2.1，Proposition 3.10。

[KRS] Jakub Krásenský, Martin Raška, Ester Sgallová, *Pythagoras numbers of orders in biquadratic fields*, Expositiones Mathematicae **40** (2022), no. 4, 1181–1228. [arXiv:2105.08860v4 全文](https://arxiv.org/html/2105.08860v4)。本稿使用 §2.1 的整基与二次子域结构，以及 Conjecture 1.6(1) 的准确陈述。

## 项目内证据索引

- [V1+V2 原稿及版本关系](../../memory/VERSIONS.md)。
- [本整理稿的固定 Gram 复核](../../audits/v3-synthesis/gram_review.md)。
- [本整理稿的 V1 复核](../../audits/v3-synthesis/v1_review.md)。
- [本整理稿的整基及全局推论复核](../../audits/v3-synthesis/basis_global_review.md)。
- [V2 特化估计逐步复核](../../audits/v2-extension/rigidity.md)。
- [独立精确核验脚本](../../verification/v2-extension/extension_verify_independent.py)及[实际运行结果](../../verification/v2-extension/extension_verification_results.json)。
