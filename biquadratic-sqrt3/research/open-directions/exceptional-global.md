# 六个例外域的四平方属均值与大范数表示

在 Dombek 猜想的六个候选例外域中，每个全正且模二为平方的整数 $`\alpha`$，只要绝对范数足够大，均为**四个整数平方之和**。若主理想 $`(\alpha)`$ 还是平方自由理想，充分大时三个整数平方就够。这两条是数域表示定理在此处的推论。以下给出不含隐常数的四平方属均值下界，并在最后三节利用 Brandt 算子及小范数覆盖，给出 **$`P(\mathcal O_{K_{3,7}})\le5`$ 的项目内证明**。其余五域的全局上界仍待证。[Dombek，猜想 2.3](https://link.springer.com/article/10.1007/s10998-026-00720-1)

## 数域定理的适用条件

令 $`I_k=\langle 1,\ldots,1\rangle`$ 为 $`k`$ 个整数平方的和，$`N=N_{K/\mathbb Q}(\alpha)>0`$。四平方空间是 Hamilton 四元数代数基变换到 $`K`$ 后的约化范数。原代数在每个奇素处分裂，在二进处局部不变量为 $`1/2`$。六域的每个二进完备化都含 $`\mathbb Q_2(\sqrt3)`$ 或 $`\mathbb Q_2(\sqrt6)`$，所以次数为偶数，基变换后的局部代数也分裂。因此 $`I_4`$ 在每个有限素处都各向同性。Krásenský–Raška–Sgallová 在导言中列出的局部表示条件还表明，任一全正平方模二整数在这些域的所有有限素处都能用三个整数平方表示。[四元数局部扩张，Voight，第 13 章](https://jvoight.github.io/quat-book.pdf#page=222) · [局部三平方条件](https://arxiv.org/pdf/2105.08860#page=2)

Schulze-Pillot 定理 5.1 明确适用于任意全实数域上的全正定秩四整格。它把定理 4.1 的结论推广到数域，要求被表示的标量有足够大范数，并在各向异性有限素处限制赋值。这里该素处集合为空。于是所有充分大范数的上述 $`\alpha`$ 都可由 $`I_4`$ 整表示。若 $`(\alpha)`$ 平方自由，则对 $`I_3`$ 可另用 Cogdell–Piatetski-Shapiro–Sarnak 的三元定理。由[迹约化域](exceptional-frontier.md)，模单位平方只有有限多个需要至少五项的平方和轨道；平方自由主理想所对应的需要至少四项的轨道也只有有限多个。[Schulze-Pillot，定理 4.1、5.1、5.2](https://www.math.uni-sb.de/ag/schulze/Preprints/talca_survey.pdf#page=11) · [Cogdell，On sums of three squares](https://jtnb.centre-mersenne.org/articles/10.5802/jtnb.385/)

## 所有有限素处的密度

以 $`\mathcal O_{\mathfrak p}`$ 的 Haar 测度为 1，令
$$
 \beta_{\mathfrak p}(\alpha)=
 \lim_{k\to\infty}q^{-3k}
 \#\{x\bmod\mathfrak p^k: x_1^2+x_2^2+x_3^2+x_4^2\equiv\alpha\bmod\mathfrak p^k\},
 \qquad q=N\mathfrak p .
$$
若 $`\mathfrak p\nmid2`$，标准四元数阶的迹配对判别式为单位，故它是已分裂代数的极大阶，可同构于 $`M_2(\mathcal O_{\mathfrak p})`$。其范数是行列式。随机矩阵第一列的两坐标公因子赋值恰为 $`j`$ 的概率是 $`q^{-2j}(1-q^{-2})`$；给定该列，第二列使行列式均匀分布在 $`\mathfrak p^j`$。因此
$$
 \beta_{\mathfrak p}(\alpha)
   =(1-q^{-2})\sum_{j=0}^{\operatorname{ord}_{\mathfrak p}(\alpha)}q^{-j}.
$$

在二进素处令 $`e=\operatorname{ord}_{\mathfrak p}(2)`$，$`f=[\mathcal O/\mathfrak p:\mathbb F_2]`$。只计至少有一个单位坐标的原始向量，便已得到下表的下界。表中的最小值对**所有平方模二的剩余类**取最小。最后一列的模型在非分歧二次底域（$`f=2`$）或 $`\mathbb Q_2`$（$`f=1`$）之上取所列多项式的根 $`\pi`$。

| 域 | 二进素处数 | $`(e,f)`$ | 每处最小原始密度 | $`\pi`$ 的多项式 |
|---|---:|---:|---:|---|
| $`K_{3,7},K_{3,13}`$ | 1 | $`(2,2)`$ | $`15/4`$ | $`X^2-2X-2`$ |
| $`K_{3,11}`$ | 2 | $`(2,1)`$ | $`3/2`$ | $`X^2-2X-2`$ |
| $`K_{3,10},K_{3,14}`$ | 1 | $`(4,1)`$ | $`3`$ | $`X^4+4X^3-14X^2-36X+6`$ |
| $`K_{6,14}`$ | 1 | $`(2,2)`$ | $`15/4`$ | $`X^2-6`$ |

奇单位的二进平方类由模 8 剩余类决定。前三个含 $`\sqrt3`$ 的二次局部模型取 $`\pi=1+\sqrt3`$。$`\sqrt{21}`$ 或 $`\sqrt{13}`$ 生成非分歧二次子域，$`\sqrt{33}\in\mathbb Q_2`$ 给出 $`K_{3,11}`$ 的分裂。$`K_{3,14}`$ 与 $`K_{3,10}`$ 的二进域相同，因为 $`14\cdot10`$ 的平方类为 3；在后者取 $`\pi=(1+\sqrt3)\sqrt{10}/2-1`$ 得表中的 Eisenstein 多项式。末行由 $`\sqrt{21}`$ 与 $`\sqrt6`$ 生成。每行的多项式都是 Eisenstein，故 $`\pi`$ 的幂给出相对整基。

为说明有限计数确实是极限密度，在原始向量集合上按模 $`\pi^{e+1}`$ 的球分割。固定一个单位坐标 $`x_i`$。当它在此球中变化，其平方均匀覆盖 $`x_i^2+\pi^{2e+1}\mathcal O_{\mathfrak p}`$。这是因为对 $`h=\pi^{e+1}t`$，增量 $`2x_i h+h^2`$ 除以 $`\pi^{2e+1}`$ 后是单位线性项加上被 $`\pi`$ 整除的二次项，逐位提升给出双射。其余坐标在各自球内变化也只改变 $`\pi^{2e+1}`$ 的倍数。因此在 $`k=2e+1`$ 原始密度已经稳定。

实际使用 $`(\pi^{2e+1})=(4\pi)`$。若 $`W`$ 为非分歧底域整数环，则向量的常数坐标模 $`8W`$，其余幂坐标模 $`4W`$。这是因为 $`\pi`$ 的多项式常数项恰被 2 整除一次。对 $`f=2`$ 取 $`W=\mathbb Z_2[\omega]`$，$`\omega^2=\omega+1`$。程序在这些至多 1024 元的有限环里计算单平方计数的四重加法卷积，减去四个根全部非单位的计数，再除以 $`q^{3(2e+1)}`$。枚举包括模二为平方的每个类，此条件可由所有系数模 2 测试。[完整密度分布](../../verification/exceptional-global/results.json) · [精确程序](../../verification/exceptional-global/check.py)

从 $`\zeta_K(2)^{-1}`$ 中剔去二进欧拉因子，再乘上表的原始密度下界，六行给出的补偿因子恰好都是 4。例如单个 $`q=4`$ 素处给 $`(15/4)/(1-4^{-2})=4`$，两个 $`q=2`$ 素处各给 2。因此
$$
 \prod_{\mathfrak p\text{ 有限}}\beta_{\mathfrak p}(\alpha)\ge\frac4{\zeta_K(2)} .
$$

## 精确的属均值和待证的尖点误差

设 $`r_4(\alpha)`$ 数有序带符号表示，$`r_{\rm gen}(\alpha)`$ 为属内各格按自同构群阶的倒数加权的平均。Siegel 乘积公式中 $`I_4`$ 的无穷因子及全域测度因子为 $`\pi^8d_K^{-3/2}N`$。全实四次 Dedekind zeta 函数的函数方程给 $`d_K^{3/2}\zeta_K(2)=16\pi^8\zeta_K(-1)`$，所以
$$
 r_{\rm gen}(\alpha)\ \ge\ \frac{N}{4\zeta_K(-1)}.
$$
判别式 $`\Delta>0`$ 的非平凡二次特征满足 $`L(-1,\chi_\Delta)=-\sum_{a=1}^{\Delta}\chi_\Delta(a)a^2/(2\Delta)`$。将三个子域的这些数乘以 $`\zeta(-1)`$ 得表中精确系数。[Siegel 归一化，Thompson，§1.7](https://getd.libs.uga.edu/pdfs/thompson_katherine_e_201405_phd.pdf#page=37)

| 域 | $`\zeta_K(-1)`$ | $`r_{\rm gen}(\alpha)/N`$ 的下界 |
|---|---:|---:|
| $`K_{3,7}`$ | $`16/3`$ | $`3/64`$ |
| $`K_{3,10}`$ | $`476/3`$ | $`3/1904`$ |
| $`K_{3,11}`$ | $`28`$ | $`1/112`$ |
| $`K_{3,13}`$ | $`104/3`$ | $`3/416`$ |
| $`K_{3,14}`$ | $`360`$ | $`1/1440`$ |
| $`K_{6,14}`$ | $`40`$ | $`1/160`$ |

对 $`(\alpha)`$ 与 2 互素的允许元素，可进一步得到精确等式。记 $`\sigma_1(\mathfrak a)=\sum_{\mathfrak b\mid\mathfrak a}N\mathfrak b`$。每个二进单位目标的所有解都原始；有限表在 $`(e,f)=(2,2),(2,1),(4,1)`$ 时分别给出恒定密度 $`4,2,4`$。因而按上表六域的顺序有
$$
 r_{\rm gen}(\alpha)=\frac{\sigma_1((\alpha))}{b_K},\qquad
 b_K=20,476,63,130,1080,150 .
$$
对非零偶目标也可计算精确属均值：二进处若 $`\pi^2\mid\alpha`$，将非原始表示写成 $`x=\pi y`$，其对密度的贡献为 $`q^{-2}\beta_{\mathfrak p}(\alpha/\pi^2)`$；若 $`\pi^2\nmid\alpha`$，贡献为零。反复代入即化为有限表中原始计数。

以 $`K_{3,7}`$ 为例，上一轮已从发表的迹枚举推得 $`N\le45{,}201{,}970`$ 的每个平方和都可写成至多五项。若能对更大范数的允许类证明
$$
  |r_4(\alpha)-r_{\rm gen}(\alpha)|\le16N^{2/3},
$$
就有 $`r_4(\alpha)>0`$，因为 $`(16\cdot64/3)^3<45{,}201{,}970`$。Schulze-Pillot 定理 5.1 给出比 $`2/3`$ 更小的误差指数 $`11/18+\varepsilon`$（取 $`0<\varepsilon<1/18`$），其大 $`O`$ 常数未在此具体求出。以下证明改用指定奇理想的显式误差和一个修正平方。[原定理与误差项](https://www.math.uni-sb.de/ag/schulze/Preprints/talca_survey.pdf#page=11) · [已有小范数覆盖](exceptional-frontier.md)

## $`K_{3,7}`$ 的奇理想 Brandt 对角估计

本节起固定 $`K=\mathbb Q(\sqrt3,\sqrt7)`$，令 $`\Lambda=\mathcal O+\mathcal O i+\mathcal O j+\mathcal O ij`$，其中 $`i^2=j^2=-1,\ ij=-ji`$。设 $`\beta`$ 全正、平方模二且 $`\mathfrak a=(\beta)`$ 与 2 互素，$`\tau(\mathfrak a)`$ 为整理想约数个数。我们证明
$$
 \left|r_4(\beta)-\frac{\sigma_1(\mathfrak a)}{20}\right|
 \le \frac{159}{20}\,\tau(\mathfrak a)\sqrt{N\mathfrak a}.
 \tag{B}
$$

**从理想到确切的范数。** Daans 等例 6.7 给出 $`K`$ 的单位生成元及其符号。由该例有 $`\mathcal O^{\times,+}/\mathcal O^{\times2}=\{1,\varepsilon\}`$，$`\varepsilon=2+\sqrt3`$。在唯一二进处以 $`\pi=1+\sqrt3`$ 为素元。环 $`\mathcal O_{\mathfrak p}/2=\mathbb F_4[\pi]/(\pi^2)`$ 的平方属于常数子域，而 $`\varepsilon\equiv1+\pi`$。故任何全正且局部平方模二的单位都是全局单位平方。[Daans 等，例 6.7](https://doi.org/10.1112/jlms.70022)

考虑局部主的整右 $`\Lambda`$-理想 $`J\subseteq\Lambda`$ 且 $`\operatorname{nrd}(J)=\mathfrak a`$。若 $`J=y\Lambda`$，则 $`y\in\Lambda`$ 且 $`\operatorname{nrd}(y)=u\beta`$，其中 $`u`$ 为全正单位。两边的四平方范数与 $`\beta`$ 均是二进处的单位平方模二，故其商 $`u`$ 也是平方模二。上段给 $`u=v^2`$，所以 $`y/v`$ 为范数恰为 $`\beta`$ 的生成元。反之每个范数为 $`\beta`$ 的元素都生成一个这样的主理想。同一主理想中这些生成元个数是 $`|\Lambda^1|=8`$：若 $`\sum y_i^2=1`$，任一非零 $`y_i^2`$ 在所有实嵌入都至多为 1，而其绝对范数为正整数，故 $`y_i=\pm1`$ 且其余均为零。

**谱估计。** 在有限的局部主理想类集
$$
 B^\times(K)\backslash B^\times(\mathbb A_{K,f})/\widehat\Lambda^\times
$$
上取标准带权内积，$`e_0`$ 为单位右理想类的指标函数归一为单位向量。定义 Hecke 算子 $`T_{\mathfrak a}`$ 按所有范数比为 $`\mathfrak a`$ 的整子理想求和。它在实处取平凡权，在二进处取恒等算子。在每个 $`\mathfrak p^k\Vert\mathfrak a`$ 处，局部阶是 $`M_2(\mathcal O_{\mathfrak p})`$，使用行列式理想为 $`\mathfrak p^k`$ 的**全部**子格，故其次数为 $`\sum_{j=0}^k q^j`$。上段说明
$`\langle T_{\mathfrak a}e_0,e_0\rangle=r_4(\beta)/8`$。[Voight，第 41 章，整子理想与 Brandt 矩阵](https://link.springer.com/chapter/10.1007/978-3-030-56694-4_41)

在这个自守空间中，一维成分是通过约化范数得到的 Hecke 特征。其在 $`T_{\mathfrak a}`$ 上的特征值都是 $`\sigma_1(\mathfrak a)`$：赋值给出 $`\mathfrak a`$ 的有限 idèle除以全局 $`\beta`$ 后，奇素处的分量属于 $`\mathcal O_{\mathfrak p}^\times=\operatorname{nrd}(\Lambda_{\mathfrak p}^\times)`$，二进处也属于 $`\operatorname{nrd}(\Lambda_{\mathfrak p}^\times)`$，因为二进处的 $`\beta`$ 能表为四平方且是单位。无穷各处 $`\beta`$ 均正。这证明相应的特征值没有额外符号，也允许非平凡中心特征。

其他不可约自守成分由全局 Jacquet–Langlands 对应转为 $`GL_2/K`$ 的尖点表示，平凡无穷权对应平行权 2。在 $`\mathfrak a`$ 的各素因子处取球向量。Blasius 定理 1 给对应酉归一化 Satake 参数 $`z_1,z_2`$ 的模均为 1。上述全部子格算子在该球向量上的特征值为 $`q^{k/2}\sum_{j=0}^{k}z_1^jz_2^{k-j}`$。这也可由球 Hecke 递推 $`T_{k+1}=T_1T_k-qZ T_{k-1}`$ 得到，$`Z`$ 为中心素元算子。于是对尖点子空间，$`T_{\mathfrak a}`$ 的算子范数至多 $`\tau(\mathfrak a)\sqrt{N\mathfrak a}`$。这里使用酉自守分解的正交性以及各奇素处的一维球向量；在二进处没有用 Eichler 阶的假设。[四元数自守分解与范数特征](https://jvoight.github.io/articles/ternary-birch-htv-062725.pdf#page=10) · [Blasius，定理 1](https://arxiv.org/abs/math/0511007)

令 $`w`$ 为 $`e_0`$ 的一维成分正交投影的模方，则
$$
 |r_4(\beta)/8-w\sigma_1(\mathfrak a)|
 \le(1-w)\tau(\mathfrak a)\sqrt{N\mathfrak a}.
$$
为确定 $`w`$，取 $`\beta=5^j`$。其理想范数为 $`5^{4j}`$，约数个数至多 $`(j+1)^4`$。由前文定理 5.1 的误差项及奇范数属公式，$`r_4(5^j)=\sigma_1((5^j))/20+o(5^{4j})`$。用 $`\sigma_1((5^j))\ge5^{4j}`$ 相除并令 $`j\to\infty`$，得 $`w=1/160`$，从而 (B) 成立。

## 与 6 互素的余项

若 $`\mathfrak a`$ 与 6 互素，定义 $`\Phi(\mathfrak a)=\sigma_1(\mathfrak a)/(\tau(\mathfrak a)\sqrt{N\mathfrak a})`$。它对理想积乘法（互素时），且
$$
 \Phi(\mathfrak a)\ge (8/9)(N\mathfrak a)^{5/16}.
$$
事实上，$`K`$ 中与 6 互素且范数小于 37 的素理想只有 5 上的两处，范数均为 25。检验方法是对 $`5\le p<37,\ p\ne7`$ 同时检验 3、7 是否为模 $`p`$ 平方；在 7 处的剩余次数为 2。对 $`q\ge25,\ k\ge2`$，有 $`q^{3k/16}\ge k+1`$，因为 $`25^{6/16}\ge3`$ 且 $`25^{3/16}\ge4/3`$。故这些素理想幂满足 $`\Phi(\mathfrak p^k)\ge q^{5k/16}`$。对 $`k=1,q\ge37`$，函数 $`(q+1)/(2q^{13/16})`$ 递增，在 $`q=37`$ 已不小于 1。最后两个 $`q=25,k=1`$ 因子的损失合计最多 $`9/8`$，由 $`(9\cdot13^2)^8>8^8 25^{13}`$ 得到。因此 $`N\mathfrak a>20{,}000{,}000`$ 时 $`\Phi>160`$，(B) 保证 $`r_4(\beta)>0`$。

## 全局五平方上界

设 $`\alpha\in\sum\mathcal O^2`$ 非零。其范数至多 $`45{,}201{,}970`$ 时由[小范数结果](exceptional-frontier.md)得证。现在设 $`N=N(\alpha)>45{,}201{,}970`$。我们构造 $`x\in\mathcal O`$，使 $`\beta=\alpha-(ux)^2`$ 对某单位 $`u`$ 正好满足上一节的条件。

3 上有两个剩余域为 $`\mathbb F_3`$ 的素理想。若 $`\alpha`$ 与 6 互素，直接取 $`x=0`$。否则设 $`S`$ 是这两处中 $`\alpha\equiv1`$ 的素位集合。选择 $`y`$ 使其在这两处恰好被 $`S`$ 中各素理想整除。$`S=\varnothing`$ 取 $`y=1`$，$`S`$ 只含一处取相应的 $`y=1-(\sqrt3\pm\sqrt7)/2`$，$`S`$ 含两处取 $`y=\sqrt3`$。两种中间元都是代数整数，绝对范数为 3，模 3 在两处的剩余分别为 $`0,2`$ 和 $`2,0`$。三种选择的绝对范数依次为 $`1,3,9`$。若 $`\alpha`$ 是二进非单位，取 $`x=y`$。若 $`\alpha`$ 为二进单位，由于已排除与 6 互素的情形，$`\alpha`$ 至少在 3 上的一处为零，此时 $`|S|\le1`$；取 $`x=(1+\sqrt3)y`$，其中 $`|N(1+\sqrt3)|=4`$。所以总有 $`|N(x)|\le12`$。无论取何单位 $`u`$，$`\beta`$ 都是二进单位且不被 3 上任一素理想整除：在 $`\mathbb F_3`$ 的非零平方只等于 1。又 $`\alpha`$ 是平方模二，减去任何平方仍是平方模二。

若 $`x\ne0`$，将已证[最优单位迹约化](exceptional-frontier.md)用于 $`x^2/\alpha`$。选取单位 $`u`$ 后，
$$
 \operatorname{Tr}\big((ux)^2/\alpha\big)
 \le 4(784/9)^{1/4}\sqrt{12}\,N^{-1/4}<13/25 .
$$
于是四个实嵌入 $`s_i`$ 的值 $`s_i((ux)^2/\alpha)`$ 均在 $`[0,1)`$ 内，$`\beta`$ 全正。由 $`\prod(1-t_i)\ge1-\sum t_i`$ 得 $`N(\beta)>(12/25)N>20{,}000{,}000`$。取 $`x=0`$ 时这两个结论直接成立。由上节，$`\beta`$ 是四个整数平方之和。添回 $`(ux)^2`$ 即得 $`\ell(\alpha)\le5`$，证毕。

此证明解决 Dombek 猜想 2.3 反向中的 $`K_{3,7}`$ 一域。更强的 $`P(\mathcal O_{K_{3,7}})=4`$ 仍待证。小范数部分依赖 Dombek 报告的迹穷举及本项目精确迹约化；谱估计使用上述文献定理。程序另核对素理想范数、18 种局部剩余情况、代数整数范数及所有阈值之间的严格不等式，没有计算数值 Hilbert 特征形式或假设某个未实测的尖点常数。[整数核验](../../verification/exceptional-global/brandt.py) · [核验记录](../../verification/exceptional-global/brandt-results.json)

## 六域统一的奇范数谱界

**定理。** 取上述六域中的任一 $`K`$。对全正、平方模二且 $`(\beta)=\mathfrak a`$ 与 2 互素的每个 $`\beta\in\mathcal O`$，有
$$
 \left|r_4(\beta)-\frac{\sigma_1(\mathfrak a)}{b_K}\right|
 \le \left(8-\frac1{b_K}\right)\tau(\mathfrak a)\sqrt{N\mathfrak a}.
 \tag{C}
$$
分母 $`b_K`$ 按上表顺序为 $`20,476,63,130,1080,150`$。故 $`\sigma_1(\mathfrak a)>(8b_K-1)\tau(\mathfrak a)\sqrt{N\mathfrak a}`$ 是这些元素的无条件四平方充分条件。证明允许某个全正非平方单位在二进处也是平方模二。

**辅助素位。** 记 $`U=\mathcal O^\times`$、$`U^+=\mathcal O^{\times,+}`$。Dirichlet 单位定理保证 $`U^+/U^2`$ 有限。若一个单位是 $`K`$ 中的平方，其平方根也是单位。因此对每个非平凡类的代表 $`u`$，可从非平凡二次扩张 $`K(\sqrt u)/K`$ 选取一个在其中惰性的奇素位，并避开 $`\mathfrak a`$ 及已选的有限多个素位；此类素位的存在由 Chebotarev 定理保证。在该素位 $`u`$ 不是局部单位平方。所得有限集合 $`S`$ 满足
$$
 U^+/U^2\ \longrightarrow\
 \prod_{v\in S}\mathcal O_v^\times/\mathcal O_v^{\times2}
 \quad\text{单射},\qquad S\cap\operatorname{supp}(2\mathfrak a)=\varnothing .
$$
可随 $`\beta`$ 改变 $`S`$；最终界与 $`S`$ 的大小和素数范数无关。

**端点及对表示数的归一化。** 令 $`K_0=\widehat\Lambda^\times`$。在 $`v\in S`$ 选择 $`\Lambda_v\simeq M_2(\mathcal O_v)`$，把局部群换为 $`H_v=\{g\in GL_2(\mathcal O_v):\det(g)\in\mathcal O_v^{\times2}\}`$；其余处令 $`H_v=\Lambda_v^\times`$。这样 $`H=\prod_vH_v`$ 是 $`K_0`$ 的开正规子群。令 $`k_\beta\in K_0`$ 在 $`v\in S`$ 为 $`\operatorname{diag}(\beta^{-1},1)`$，其余处为恒等。右平移 $`R(k)f(z)=f(zk)`$ 因正规性而作用于
$$
 X_H=B^\times(K)\backslash B^\times(\mathbb A_{K,f})/H .
$$
它在商 Haar 测度给出的加权内积下为酉算子，特别是端点 $`[1]`$、$`[k_\beta]`$ 的权重相等。中心的整数单位包含在 $`H`$ 中；各点的权重可同样按模中心单位的稳定子计算。

令 $`e_0`$ 为 $`[1]`$ 的归一化指标函数。如上节一样取全部相对范数为 $`\mathfrak a`$ 的子理想算子 $`T_{\mathfrak a}`$。在各 $`v\in S`$ 它取恒等。取其右陪集代表 $`t_i`$，在 $`\mathfrak a`$ 的支撑外均取 1；它们与 $`\Lambda`$ 的相应整右子理想一一对应。辅助素位没有增加每个子理想的计数。

给定 $`t_i`$，其端点等于 $`[k_\beta]`$ 当且仅当 $`t_i=y k_\beta h`$，其中 $`y\in B^\times(K)`$、$`h\in H`$。此时底层理想是 $`y\Lambda`$，$`\operatorname{nrd}(y)/\beta`$ 是全正单位。在 $`v\in S`$，有 $`t_{i,v}=1`$ 且 $`\operatorname{nrd}(k_{\beta,v})=\beta^{-1}`$，故该单位在 $`S`$ 的每一处为平方。由单射，它是全局单位平方；从而 $`y\Lambda`$ 有范数恰为 $`\beta`$ 的生成元。反之，若该理想有这样的生成元 $`y`$，则 $`y^{-1}t_i\in K_0`$，且其在 $`S`$ 的行列式等于 $`\beta^{-1}`$，故 $`k_\beta^{-1}y^{-1}t_i\in H`$。两向都已证明。每个符合条件的理想仍有恰好八个范数为 $`\beta`$ 的生成元，因为任何全实域的标准四元数阶均有 $`|\Lambda^1|=8`$。于是
$$
 \langle T_{\mathfrak a}R(k_\beta^{-1})e_0,e_0\rangle=r_4(\beta)/8 .
$$
这里 $`R(k_\beta^{-1})e_0`$ 的支撑正是 $`[k_\beta]`$；公式也适用于这两个端点不同的情形。

**谱和定标。** 分解该空间为通过约化范数的一维自守成分及其正交补。对第一部分，所有 $`t_i k_\beta^{-1}`$ 作用相同，其范数除以全局 $`\beta`$ 后属于 $`\operatorname{nrd}(H)`$：在 $`S`$ 该商等于 1，在其余奇素处为任意局部单位，在二进处是 $`\beta^{-1}`$，后者为局部阶单位的范数。全正的 $`\beta`$ 是定义在本数域上的四元数元素的范数（Hasse–Schilling 范数定理，亦由数域四平方定理得到）。因此组合算子在每个一维成分上作用为 $`\sigma_1(\mathfrak a)`$。在正交补上，Jacquet–Langlands 对应及 Blasius 界与上文相同：$`\mathfrak a`$ 处保留全极大紧子群，故全部子格的球算子在尖点部分范数至多 $`\tau(\mathfrak a)\sqrt{N\mathfrak a}`$；在 $`S`$ 插入的是酉平移，不增加这个上界。此处应用全局对应的任意中心特征、任意有限开紧水平版本。[Jacquet–Langlands 原著，第 16 节](https://publications.ias.edu/node/60) · [全局对应的定理表述](https://virtualmath1.stanford.edu/~conrad/JLseminar/Notes/L20.pdf#page=2) · [Blasius，定理 1](https://arxiv.org/abs/math/0511007)

固定这次所取的 $`S,H`$，令 $`w_H`$ 为 $`e_0`$ 投影到一维谱之和的模方。取避开 $`2`$ 和 $`S`$ 下方所有有理素数的有理素数 $`p`$，用 $`\beta_j=p^{2j}`$ 定标。每个 $`\beta_j`$ 在 $`S`$ 的行列式平方类都平凡，可在本次定标中取 $`k_{\beta_j}=1`$，每个目标都是同一水平 $`H`$ 的对角项。由于 $`\tau((p^{2j}))=O((j+1)^4)`$、$`\sigma_1((p^{2j}))\ge N(\beta_j)=p^{8j}`$，用四平方数域渐近和已知属均值 $`\sigma_1((p^{2j}))/b_K`$ 比较，得到
$$
 w_H=\frac{1}{8b_K}.
$$
这一等式适用于每一个按上法选出的 $`S`$。将其代入原 $`\beta`$ 的矩阵项，并用两正交部分的模方分别为 $`w_H,1-w_H`$，即得 (C)。全局五平方的推论目前仅在前文已另外控制小范数及余项的 $`K_{3,7}`$ 得到。
