# 用模数的多项式值猜单位群指数，最多能覆盖多少输入？

上一稿给出一个确定性四平方算法。对奇数 $`n`$，只要得到一个正整数 $`E`$，使每个素因子 $`p\mid n`$ 都满足 $`p-1\mid E`$，就可以计算模二平方解并还原四平方表示。Carmichael 数可直接取 $`E=n-1`$。一种推广是按位长多试一些 $`n-j`$、$`n^j-1`$ 等值，甚至把所有值的素因子都用上。本稿证明，在多项式次数和描述长度的限制下，这种指数证书能覆盖的输入数量有最优阶。[上一稿定理 2](deterministic-next.md)

## 定理

设 $`X=2^{L-1}`$，考虑 $`X\le n<2X`$ 中的 $`L`$ 位整数。对每个位长预先选取一组非零整系数多项式 $`\mathcal F_L`$。假设多项式个数、总次数及全部系数的总二进制长度均至多 $`L^A`$，其中 $`A`$ 是固定常数。多项式可以随位长任意变化。称 $`n`$ 被这组多项式覆盖，如果存在某个正整数 $`E`$，满足

1. 每个 $`p\mid n`$ 的 $`p-1`$ 都整除 $`E`$，此处及下文的 $`p`$ 均为素数。
2. $`E`$ 的每个素因子至少整除一个非零的 $`F(n)`$，其中 $`F\in\mathcal F_L`$。

这个定义允许提高所有已获得的素因子的幂次。给定多项式列表时，实际只需取 $`V=\prod_{F(n)\ne0}|F(n)|`$ 及 $`E=V^L`$，因为 $`p-1<2^L`$，其中任一素因子的重数小于 $`L`$。逐项求值、连乘与乘方均在输入位长的多项式时间内完成。**可覆盖的整数数目至多为**
$$
O_A\!\left(\frac{X\log\log X}{\log X}\right).
$$
**这个阶可以达到。** 存在一族多项式描述长度为 $`L^{O(1)}`$，即使只计奇数，也至少覆盖 $`\gg X\log\log X/\log X`$ 个输入，而且覆盖下界所用的指数可确定性地在多项式位时间内写出。

## 上界证明

以下常数可依赖 $`A`$。写 $`H=\prod_{F\in\mathcal F_L}|c_F|`$，其中每个 $`c_F`$ 任取 $`F`$ 的一个非零系数。空乘积取 1。位长限制给出 $`\log(2H)\ll L^A+1`$。若 $`q\nmid H`$，每个 $`F`$ 模 $`q`$ 都是非零多项式，它们全部的根合计至多 $`L^A`$ 个不同剩余类。这一步也适用于常数多项式。

令
$$
Y=\exp(L^{3/4}),\quad Z=X/L^{A+4},\quad Q=L^{A+4},\qquad
\mathcal S=\{q\text{ 素数}:q\le Q\text{ 或 }q\mid H\}.
$$
对充分大的 $`L`$，有 $`2<Y<Z<X`$ 及 $`|\mathcal S|\le L^B`$，可取固定 $`B=A+6`$。先处理三种例外输入。

**所有素因子均不超过 $`Y`$。** 取 $`\sigma=1-1/\log Y`$。这类输入数至多为
$$
(2X)^\sigma\prod_{p\le Y}(1-p^{-\sigma})^{-1}
\ll X\exp\{-cL^{1/4}+O(\log L)\}\ll X/L^2 .
$$
第一步用 $`1\le(2X/n)^\sigma`$ 后把求和扩大到全部仅含这些素因子的正整数。因 $`p^{1/\log Y}\le e`$，乘积的对数为 $`O(\sum_{p\le Y}1/p)=O(\log\log Y)`$。

**含有大于 $`Z`$ 的素因子。** 这类输入数至多为 $`2X\sum_{Z<p<2X}1/p`$。由 $`\pi(u)\ll u/\log u`$ 分部求和，
$$
\sum_{Z<p<2X}1/p
\ll 1/\log X+\int_Z^{2X}\frac{du}{u\log u}
\ll_A \frac{\log L}{L}.
$$

**含有 $`p>Y`$，且 $`p-1`$ 的素因子全都在 $`\mathcal S`$。** 取 $`\tau=1-1/(2B)`$。将 $`\mathcal S`$ 中的素数按递增顺序排列为 $`q_j`$。由 $`q_j\ge j+1`$ 得
$$
\log\prod_{q\in\mathcal S}(1-q^{-\tau})^{-1}
\ll_\tau\sum_{j\le L^B}(j+1)^{-\tau}\ll_A L^{1/2}.
$$
因此这类 $`p`$ 的倒数和至多为
$$
\sum_{\substack{a\ge Y/2\\q\mid a\Rightarrow q\in\mathcal S}}\frac{1}{a}
\le (Y/2)^{-(1-\tau)}\prod_{q\in\mathcal S}(1-q^{-\tau})^{-1}
\le\exp\{-c_A L^{3/4}+O_A(L^{1/2})\}.
$$
其中 $`q\mid a`$ 仅取素数。用 $`a=p-1`$ 并将此和乘以 $`2X`$，即得本类输入的上界 $`O_A(X/L^2)`$。这里用到的素数估计只需 Chebyshev 上界及素数倒数和的上界。[Kowalski，附录 C，命题 C.3.1](https://people.math.ethz.ch/~kowalski/probabilistic-number-theory.pdf) · [Granville 的光滑数与 Rankin 方法综述](https://www.cambridge.org/core/books/abs/algorithmic-number-theory/smooth-numbers-computational-number-theory-and-beyond/F12F1F15158975567C6002EC11394B30)

其余输入中必有一个素因子 $`Y<p\le Z`$，使 $`p-1`$ 有一个素因子 $`q\notin\mathcal S`$。对每个这样的 $`p`$ 固定一个这样的 $`q`$。若 $`n=pt`$ 被覆盖，则 $`q\mid E`$，从而某个 $`F(n)\equiv0\bmod q`$。因 $`p\equiv1\bmod q`$，有 $`F(n)\equiv F(t)\bmod q`$。这个 $`q>Q`$ 且 $`q\nmid H`$，所以 $`t\le 2X/p`$ 中的候选数至多为 $`L^A(2X/(pq)+1)`$。对各个 $`p`$ 求和，得到
$$
 \frac{2XL^A}{Q}\sum_{p\le Z}\frac1p+L^A Z
 \ll_A X/L^2 .
$$
这已经允许一个输入被重复计数。与三类例外相加便得上界，因 $`\log L/L`$ 与 $`\log\log X/\log X`$ 同阶。

**覆盖集中在小余因子上。** 对任意固定 $`J>0`$，在上面改取 $`Q=L^{A+J+3}`$、$`Z=X/L^{A+J+3}`$，相应增大 $`B`$。保留含有大于 $`Z`$ 的素因子的输入，其他三项的总计数为 $`O_{A,J}(X/L^J)`$。因此除了至多这么多个例外，被覆盖的数均形如 $`pt`$，其中 $`p`$ 是素数，$`t\le 2L^{A+J+3}`$。

**平衡半素数上的界更强。** 固定 $`0<\delta<1/2`$。具有某个素因子 $`X^\delta\le p\le X^{1-\delta}`$ 且被覆盖的输入，数目为
$$
 O_{A,\delta}\!\left(X\exp\{-c_\delta\sqrt{\log X\log\log X}\}\right).
$$
为证明此式，取 $`U=\exp(\sqrt{L\log L})`$，令 $`\mathcal S`$ 包含所有不超过 $`U`$ 或整除 $`H`$ 的素数。置 $`1-\tau=(\log L)/(4\log U)`$。不超过 $`U`$ 的素数满足 $`q^{1-\tau}\le L^{1/4}`$，大于 $`U`$ 的额外素数至多 $`O(L^A)`$ 个。因此
$$
\log\prod_{q\in\mathcal S}(1-q^{-\tau})^{-1}
\ll L^{1/4}\log L+L^A U^{-\tau}=o(\sqrt{L\log L}).
$$
若 $`p-1`$ 仅有 $`\mathcal S`$ 中的素因子，像上面一样取倒数和，使用 $`p-1\ge X^\delta/2`$，得到 $`\ll\exp(-c_\delta\sqrt{L\log L})`$。否则选 $`q\mid p-1`$ 且 $`q>U,\ q\nmid H`$。对 $`t=n/p`$ 计模根并对 $`p`$ 求和，所得上界为 $`O(X L^A\log L/U+L^A X^{1-\delta})`$。这就证明了所称的界。特别地，当 $`n\in[X,2X)`$ 的两个素因子都在 $`[\sqrt X/2,2\sqrt X]`$ 内时，可以取 $`\delta=1/3`$。这样的半素数总数 $`\gg X/(\log X)^2`$，只需取两个不同的素数都在 $`[\sqrt X,\sqrt{3X/2}]`$ 内。因此其中能被这种指数证书覆盖的比例趋于零。

## 下界和算法意义

取 $`K=L`$，用多项式
$$
F_L(T)=K!\prod_{j=1}^{K}(T-j).
$$
次数为 $`K`$，系数绝对值之和至多 $`K!\prod_{j=1}^K(1+j)`$，故全部系数的总位长为 $`O(K^2\log(2K))`$。在 $`T=n`$ 处直接连乘就能得到位长 $`O(L^2)`$ 的正整数 $`E=F_L(n)`$，这里取 $`L`$ 充分大。

若 $`n=pt`$ 且 $`1\le t\le K`$，则 $`p-1\mid n-t`$。对 $`t`$ 的每个素因子 $`r`$，有 $`r-1\mid K!`$。因此所有这些 $`n`$ 都被 $`E`$ 覆盖。只取奇数 $`t`$，令素数 $`p`$ 遍历 $`[X/t,2X/t)`$。对充分大的 $`X`$，有 $`p>\sqrt{2X}`$，故每个所得 $`n`$ 都是奇数且只计一次。素数定理对所有这些 $`t`$ 一致给出素数数目 $`\gg X/(t\log X)`$，因为 $`X/t\ge X/L\to\infty`$。又因 $`\sum_{t\le K,\ t\text{ 奇}}1/t\asymp\log K`$，得到所称下界。这个子族本身也可用试除小余因子来处理。下界的用途是证明计数量级最优。

本结论约束的是通过固定多项式值取得全部 $`p-1`$ 的素因子这一充分条件。实际四平方算法有时在缺少这个条件时也能提前找到模解。根据输入的最大公因数自适应地构造新数，或直接寻找模二平方点，都可能超出这里的多项式族。Pollack–Treviño 已由另一种算法无条件覆盖正下密度的输入。一般输入的确定性多项式时间四平方表示仍开放。这里是项目内证明，尚未核定优先权。[Pollack–Treviño，第 5 节](https://math.colgate.edu/~integers/sjs15/sjs15.pdf)

也有一个可以直接应用的无限子族。若 $`\operatorname{rad}(\varphi(n))\mid n-1`$，那么对所有 $`p\mid n`$，$`p-1`$ 的每个素因子都整除 $`n-1`$。于是只输入奇数 $`n`$，取 $`E=(n-1)^L`$ 就能确定性地得到四平方表示。这种被称为 radimichael 数的合数包含无穷多个非 Carmichael 数，McNew 与 Wright 的定理 2.2 取 $`k=3`$ 还保证其中有无穷多个仅含两个素因子的数。McNew 对固定条件 $`\operatorname{rad}(\varphi(n))\mid n-1`$ 已给出专门的更强计数上界。上面的最优阶允许多项式族随位长改变，且可组合多个多项式值。[McNew 的原论文](https://arxiv.org/abs/1210.2001) · [McNew–Wright，定理 2.1–2.2](https://www.nathanmcnew.com/radimichael.pdf)

## 有限核查

程序对 10、13、16、19 位整数各遍历整个奇数区间。用试除所得的 $`\operatorname{lcm}_{p\mid n}(p-1)`$ 检查实际指数，同时用区间素数计数独立核对下界子族的大小。四个子族分别有 151、1,024、6,737、47,459 个输入，全部通过。最小测试区间已有失败例 $`517=11\cdot47`$。此时 $`K=10`$，所需最小指数为 230，而 $`F_{10}(517)\equiv50\bmod230`$，遗漏素因子 23。渐近上界和下界来自上面的证明。[核验程序](../../verification/four-square-frontier/check.py) · [输出与脚本哈希](../../verification/four-square-frontier/results.json)
