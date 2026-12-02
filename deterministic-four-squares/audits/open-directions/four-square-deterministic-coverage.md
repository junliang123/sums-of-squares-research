# 确定性整数四平方的覆盖与剩余问题

## 起点与核验范围

本记录复核奇模圆锥归约、可选乘子归约和固定乘子扫描之后的定量结果，包括候选的构造、证书到四坐标的确定性成本，以及各项算法覆盖的输入集合。有限检验采用已知平方和或小范围完全枚举作独立对照。

## 可以从输入运行的算法

设 $`L=\operatorname{bitlength}(2n-1)`$。对奇 $`n`$ 令 $`r=\lfloor\sqrt{2n-1}\rfloor`$，依次试 $`p_j=2n-1-(r-j)^2`$。当 $`p_j\equiv5\bmod8`$ 时尝试模幂与 Cornacchia 下降，验证整数等式即可接受。朴素算术每次 $`O(L^3)`$ 位操作。默认的前 $`L^3`$ 项合计 $`O(L^6)`$，对每个充分大的 $`X`$，其在 $`X<n\le2X`$ 中的奇输入失败数为 $`O(X(\log\log X)^2/(\log X)^2)`$。对任意固定 $`B>0`$ 取位长的 $`\lceil B\rceil+2`$ 次幂作为预算，失败数为 $`O_B(X/(\log X)^B)`$。命中时给出相邻坐标，偶数由奇部恢复普通四平方。[近平方窗口、误差与反例](../../research/open-directions/four-square-near-square.md)

独立审读核对了将 $`(r,s)`$ 送入两个线性候选的像格指数、对数幂模数的 Siegel–Walfisz 误差、Jacobi 字符的一阶和正交关系，以及截断乘法逆的均方误差。独立的第二条证明用按位长共用的稀疏平方移位表与 Mikawa 的素数加平方均方定理，也得任意固定负对数幂的异常上界。审读核对了 Mikawa 定理 1 的 $`\Theta=1`$、式 (2.5)、两次 Cauchy–Schwarz 及大分母和小分母两段；该构造的候选数多项式次数较高。[稀疏移位证明](../../research/open-directions/four-square-sparse-shifts.md) · [Mikawa](https://doi.org/10.21099/tkbjm/1496162263)

可在本方向目录运行下列命令。第一条尝试相邻坐标，第二条还运行正负指数法。成功时输出整数坐标及证书，预算用尽时输出 $`\texttt{budget_exhausted}`$。例如 $`1177=2^2+1^2+34^2+(-4)^2`$，近平方偏移 $`j=18`$。在 $`n=43`$ 上，所有 $`85-t^2>1`$ 都是合数，近平方素数判据穷尽；$`85=9^2+2^2+0^2`$ 仍给出相邻四平方。

~~~powershell
py -3 verification/four-square-deterministic-coverage/search.py 1177 --near-only
py -3 verification/four-square-deterministic-coverage/search.py 43
~~~

## 对每个输入都成立的乘子计数

固定 $`0<\delta<1/2`$，对每个充分大的奇 $`n`$，在 $`n^{1/2+\delta}\le M\le n`$ 中一致有
$$
 \#\{M/2<m\le M:\ m\text{ 奇},\ 2mn-1=x^2+y^2\}
 \asymp_\delta \frac{M}{\sqrt{\log n}}\,
   \exp\!\left(\sum_{\substack{p\mid n\\p\equiv3\bmod4}}\frac1p\right).
$$
Tolev 统计有重数的高斯整点。下界对小分裂素数只筛去一侧的高斯素因子，使同一范数的剩余重数有仅依赖 $`\delta`$ 的上界。上界用 Shiu 定理。审读逐项复算模 $`4n`$ 的纤维、基本筛引理的 Mertens 条件、余项的两项幂节省及最后的重数。Iwaniec 已有同型局部因子，稿件核对了原文误差适用范围。该逐输入计数推出每个位长 $`L`$ 存在一张共用的 $`O_\delta(L^{3/2})`$ 项乘子表。联合界证明其存在；表的统一生成、以及从候选获得某一对整数坐标，各自需要算法。[乘子计数、建议表与最小乘子的反例](../../research/open-directions/four-square-many-multipliers.md) · [Tolev](https://arxiv.org/pdf/1106.3474) · [Iwaniec](https://matwbn.icm.edu.pl/ksiazki/aa/aa29/aa2914.pdf)

另一项逐输入保证适用于每个素因子可选 $`p-1`$ 或 $`p+1`$ 的指数条件。给出一个正整数 $`E`$，若逐素因子至少一侧的奇部整除 $`E`$，就能由 $`n,E`$ 取得四平方。自动选择小种子使用 Dirichlet GRH 的外部定理；给定种子的版本只用初等代数。取 $`E=(n-1)^L`$ 得到只给 $`n`$ 的算法和无穷多个超出旧减号充分条件的半素数。审读分别核对了四阶元落在素域的情形、零因子分母、素数幂提升、Bach–Sorenson 的双二次域判别式，以及 Maynard 定理 3.4 的线性式条件。[正负指数算法](../../research/open-directions/four-square-signed-exponents.md)

## Prachar 的假设与 2026 年 11 月的核验记录

Pollack–Treviño 2018 年第 5 节已无条件给出普通四平方确定性算法的正下密度输入。他们还由 Prachar 1964 年定理 1，在 ERH 下得到普通四平方的密度一结果。原文第 409 页指定的是**所有 Dirichlet $`L`$ 函数**的黎曼假设，断言几乎所有整数有 $`d=p+t^k`$，$`t<(\log p)^{c_1(k)}`$。1965 年的同题第二篇在无此假设下给幂次范围。前一定理取 $`k=2`$，限制到 $`d=2n-1\equiv1\bmod4`$ 时异常数仍为 $`o(X)`$。在该剩余类中 $`p=2`$ 不可能，$`t`$ 偶且 $`p\equiv1\bmod4`$。由 Schoof 的确定性素数二平方算法和既有相邻坐标恒等式，得到相邻坐标版本的密度一。它的平方底数接近零，本轮近平方证明控制的是底数距 $`\sqrt d`$ 的偏移。[Prachar 1964，原页扫描](https://gdz.sub.uni-goettingen.de/id/PPN362162050_0068?tify=%7B%22pages%22%3A%5B421%5D%7D) · [Prachar 1965，第二篇](https://doi.org/10.1007/BF01313444) · [Pollack–Treviño，第 5 节](https://math.colgate.edu/~integers/sjs15/sjs15.pdf#page=14)

Sutherland 记录了 Sernau 精简的 Alpöge–Claude 证明，提交号为 $`\texttt{72fead102f663d5c7a407964a13dc0cf9d977207}`$。其 $`\texttt{LFunction_eq_zero_re}`$ 对每个非零模数的任意复 Dirichlet 特征和 $`0<\Re s<1`$ 的零点都给出 $`\Re s=1/2`$；另有右半平面非零定理。记录包括 Lean v4.35.0 及多个核验器对相应导出的检查。故引用该外部定理即可解除 Prachar 在此处的 ERH 前提。这里只核对原定理、形式陈述与外部运行记录，未在本机重编 Lean。四平方的算法和异常界仍是项目内数学审读。Pollack–Treviño 的全输入辅助素数法另用 Heath-Brown 的最小素数猜想；经典 Dirichlet GRH 类界允许 $`O(q^2\log^2 q)`$ 量级的首个素数，顺次检索成本随模数本身增长。[Sutherland 核验记录和形式陈述](https://math.mit.edu/~drew/shortgrh/) · [Bach–Sorenson，定理 5.3](https://doi.org/10.1090/S0025-5718-96-00763-6)

一般整数上产生一个随机表示的算法应归属 Rabin–Shallit、Pollack–Treviño 等工作。项目的 $`\texttt{FOUR-ALL-SAMPLE}`$ 还要求全部有序带符号表示严格等概率，位成本取期望。这里的确定性结论按单次最坏位成本及实际成功的输入集合陈述。[Pollack–Treviño](https://math.colgate.edu/~integers/sjs15/sjs15.pdf) · [严格均匀采样](../../research/open-directions/four-squares.md)

## 已运行的精确检查

| 对象 | 实际核验 |
|---|---|
| 近平方搜索 | 三个倍增区间合计 93,557 个素数候选逐个恢复并验证相邻四平方。另有 2048 位样例、631 个局部联合单位计数、Jacobi 字符矩及可重建的长失败前缀。[证书](../../verification/four-square-deterministic-coverage/near-square-results.json) |
| 乘子 | $`3\le n\le511`$ 的 255 个奇数，共 32,895 个奇乘子，16,821 个可作二平方。独立核对 256 个高斯筛事件交集、120 个范数的剩余重数及最长 598 位的前缀反例。[证书](../../verification/four-square-deterministic-coverage/multiplier-results.json) |
| 稀疏移位 | 对三个缩小参数的素数窗口精确核查权重、相位不等式和坐标。最大一次有 8,192 个输入，8,127 个素数命中、37 个平方直接解、28 个未中。实际窗口与渐近证明所选大参数分别列出。[证书](../../verification/four-square-deterministic-coverage/sparse-results.json) |
| 正负指数 | 加号和混合指数分别覆盖测试的 699 个奇模数，另核非可逆分母、397 位含重因子的模数和不满足旧充分条件的半素数。核验时可用已知因子生成输入 $`E`$，构造只收到 $`n,E`$ 或仅 $`n`$。[证书](../../verification/four-square-deterministic-coverage/torus-results.json) |

命令行入口还遍历了全部 1 至 1024。近平方分支给出 993 组，指数分支补齐其余 31 组；每组复算四个平方之和。以二进制 `0b101011` 输入 43，指数分支得到 $`(-5,0,-3,-3)`$。[程序入口](../../verification/four-square-deterministic-coverage/search.py) · [实跑记录](../../verification/four-square-deterministic-coverage/torus-results.json)

## 仍缺的具体引理

若走二平方乘子路线，需要一个统一的确定性算法，在每个奇输入上用 $`L^{O(1)}`$ 位运算产生可复查的 $`(m,x,y)`$，其中 $`1\le m\le n`$ 为奇数且 $`2mn-1=x^2+y^2`$。具体可以分别证明短表的显式构造与至少一项的坐标解码，也可以直接构造圆锥点。按顺序试最小的 $`m`$，存在首个可用值至少为 $`(1-o(1))\log n`$ 的无限族；在固定乘子的近平方素数扫描中，还存在长度 $`\gg\log d\log\log d`$ 的失败前缀。这些反例只约束各自的扫描。四平方全输入目标、外部同行评审及本轮新主张的正式形式化仍开放。
