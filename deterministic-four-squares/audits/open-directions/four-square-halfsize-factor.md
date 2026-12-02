# 四平方全输入构造的第二轮审读

本记录复核半位长分解归约与短证书的构造。此前的独立核验见[历次复核摘录](four-square-reviews.md)。对全部正整数输入的确定性多项式位时间目标仍开放。

## 已闭合的构造与成本

对每个二进制输入 $`n>0`$，新的归约确定地产生 $`d<4\sqrt n`$。只要给出 $`d`$ 的完整分解，程序便能用确定性多项式位运算**返回四个整数坐标**。只有这一次分解查询。空间与成本均按 $`n`$ 的位长 $`L`$ 计，不预设 $`n`$ 的任何因子。[半位长构造](../../research/open-directions/four-square-halfsize-factor.md)

设 $`F(k)`$ 为某个统一确定性完整分解算法在至多 $`k`$ 位正整数上的最坏位成本。代入该算法，对所有输入的总成本为
$$
     F(\lceil L/2\rceil+2)+L^{O(1)} .
$$
现有命令行复现用试除，故自身为 $`O(n^{1/4}L^{O(1)})`$。若代入 Harvey 的已发表确定性分解算法，可得 $`n^{1/10+o(1)}`$ 位上界。这个可引用的例子不主张最优，也不是随附代码的实测界。2026 年 Rudich–Rousseau 预印本给出统一机器的 $`N^{o(1)}`$ 分解界。另有 Cogentic 预印本定理 1.1 陈述对每个合数 $`N\ge4`$ 确定性找一个真因子用 $`O(\exp(3(\ln N)^{3/4}))`$ 位操作。后者配合确定性素性判定及递归，在乘上 $`O(\log N)`$ 个节点的代价后提供完整分解。各文的输入均是需要分解的整数 $`N=d`$。这些较新的上界仍未给出以 $`L`$ 为自变量的多项式界。本项目只核对接口，没有重做上述分解论文的验证。[Harvey](https://doi.org/10.1090/mcom/3658) · [Rudich–Rousseau 原稿与证书](https://github.com/IsaacRudich/SubexponentialDeterministicFactoring) · [Cogentic 定理与模型](https://raw.githubusercontent.com/google-research/google-research/master/cogentic_research_papers/deterministic_factoring_l34/README.md) · [确定性素性判定](https://doi.org/10.4007/annals.2004.160.781)

独立复核了以下会影响结论的接口。

- **解析输入。** 小分裂素数的张成证明每次只用一个双二次域。其判别式至多 $`16t^3`$，代入 Bach–Sorenson 定理 5.1 给出 $`(12\,\mathrm{bitlength}(t)+27)^2`$ 的扫描上限。证明中遍历全部非零线性泛函，执行时只对同一张表做一次消元。较一般的单辅助素数版本用次数 $`2^{r+1}`$ 的初等阿贝尔扩张，须把次数计入候选数。两处涉及的函数都可分解成 Dirichlet $`L`$ 因子。[Bach–Sorenson](https://doi.org/10.1090/S0025-5718-96-00763-6) · [Sutherland 核对的命题和源码](https://math.mit.edu/~drew/shortgrh/)
- **格与输出。** 从 $`a\mid b^2+t,\ t\mid 1+av^2`$ 得到正定 Gram 矩阵 $`G`$，其顺序主子式为 $`a,t,1`$。要约化的是 $`J=\operatorname{adj}G`$，因 $`J_{33}=t`$。用行基 $`B`$ 时实际输出 $`BJ e_3`$ 的三项。整数 LLL 的 $`\delta=7/8`$ 保证幺模三维格的第一约化向量平方长至多 $`8/5<2`$。故首向量为单位向量，大小约化使后两个向量与它正交，余维二可继续相同论证。坐标乘去掉的平方因子、补上 $`x_0`$ 并恢复二的幂即完成构造。
- **文献归属。** Pollack–Schorn 定理 4 给出已知分解的随机期望多项式三平方算法，第 4 节已有属特征、三元格与伴随矩阵方法，第 5.2 节也讨论从近平方开始扫描。Bosma–Stevenhagen 第 3、6 节给出属基及随机步骤可由求小非剩余确定化的条件。给定分解的确定性三平方因此已有文献方法可推得。本轮贡献在于明确的半位长接口、特征表的满秩证明、包括 $`3\bmod8`$ 分支的算法和可执行坐标证书。上轮对 Pollack–Treviño 第 5 节、Prachar 与密度一的归属继续适用。密度估计不足以填补这次分解查询。[Pollack–Schorn](https://www.pollack-math.net/finding3squares-6.pdf) · [Bosma–Stevenhagen](https://doi.org/10.5802/jtnb.170) · [Pollack–Treviño](https://math.colgate.edu/~integers/sjs15/sjs15.pdf#page=14) · [上轮的文献审读](four-square-deterministic-coverage.md)

## 精确的剩余问题

1. **固定近平方坐标。** 每个 $`d\equiv1,2\bmod4`$ 都是某个 $`2\,\mathrm{bitlength}(d)+O(1)`$ 位输入的指定余数。对任意奇整数 $`N`$，能取 $`d=2N`$。完整分解所有这些余数与一般整数分解双向归约。若只要求构造该余数的三平方，是否能避开分解仍然开放。[显式嵌入](../../research/open-directions/four-square-gram-certificate.md)
2. **允许选择坐标。** 对奇 $`u`$，可自行选择规定奇偶性的 $`x`$，找 $`h^2t=u-x^2>0`$ 和满足上述两项整除的 $`a,b,v`$。从任何四平方表示可用两次整 Bézout 与向量积反向制出 $`O(\log(2u))`$ 位的证书。这使未决引理与原目标双向等价。取 $`r=\omega(d_{\rm odd})`$ 时，另有一步较弱的进展：仅用 $`d`$ 和上界 $`R\ge r`$ 就能列出 $`O(4^R(\log(2d))^2)`$ 范围的辅助素数，其中至少一项 $`-\ell`$ 在模 $`d`$ 下有平方根，另一侧的小模根可以试出。即便 $`r=O(\log\log d)`$ 使表可在多项式时间生成，在未分解的复合 $`d`$ 上得到一列中的一个有效根仍待证。附带的有限检查以穷举根表模拟这一步。[无分解的证书](../../research/open-directions/four-square-gram-certificate.md) · [辅助素数与模开方](../../research/open-directions/four-square-halfsize-factor.md)
3. **直接求模圆锥点。** 按位长预先给出的任意多项式个、多项式位长的第一坐标，均能被一个 $`O((\log L)^2)`$ 位的平方自由数的奇倍数同时排除。对每个充分大 $`L`$，甚至有 $`L`$ 位奇数，使每个圆锥点的两个最小绝对剩余都大于 $`\exp(cL/\log L)`$。这约束坐标的数值范围，书写其二进制表示仍只需 $`O(L)`$ 位。证明亦覆盖按 $`n,\lfloor\sqrt n\rfloor`$ 预定的整多项式候选。上轮共同表的元素是乘子 $`m`$，因而不受固定坐标表结论直接约束。[阻断定理与适用范围](../../research/open-directions/four-square-conic-fixed-coordinates.md)
4. **从指定的可用乘子取二平方坐标。** 输入承诺 $`q=2mn-1`$ 可表为二平方，直接取 $`q`$ 就归约到普通二平方搜索。反向，给可表的任一正奇数 $`q`$，必有 $`q\equiv1\bmod4`$，故可取奇 $`n=(q+1)/2,\ m=1`$。这说明适用于每个已指定可用 $`m`$ 的通用解码器必须处理任意可表奇数。若算法可根据输入同时挑选 $`m`$ 和证书，则通用解码器只是充分条件。可用乘子数、按位长构出会命中的表，以及对命中项输出坐标，仍是三个分别计费的步骤。[上轮逐输入计数](../../research/open-directions/four-square-many-multipliers.md)

## 本轮精确计算

在本方向目录运行以下命令。第一个命令处理一个二进制输入。后三个程序重算各自的 JSON 与脚本哈希。

~~~powershell
py -3 verification/four-square-halfsize-factor/check.py --n 0b11100111 --certificate
py -3 verification/four-square-halfsize-factor/check.py
py -3 verification/four-square-gram-certificate/check.py
py -3 verification/four-square-halfsize-factor/conic_obstruction.py
~~~

第一个命令返回 $`231=15^2+2^2+(-1)^2+1^2`$，并给出 $`d=6,\ a=5,\ b=2,\ v=1`$ 及整数换基矩阵。全量程序对 $`1\le n\le10000`$ 的每个输入验算四个坐标，其中 8584 个输入进入三元格路径，另检查了 4 个具有易分解余数的 480 至 499 位输入和 $`t\le2047,\ t\equiv3\bmod8`$ 的全部 207 个平方自由核。大型样本由已知构造生成，计时不能外推至一般余数。[四平方运行及中间矩阵](../../verification/four-square-halfsize-factor/results.json)

逆构造覆盖 $`[-6,6]^3`$ 中全部 2196 个非零有符号三元组，同时检验了 $`d\le10000`$ 的全部 5000 个允许余数的嵌入。在 $`d\le1200`$ 的 600 个允许余数上，模拟模根程序找到的最小有效辅助素数最大为 349。独立的 128 位阻断例用 $`3931,3181,2539,2063`$ 同时排除全部 $`|x|\le128`$，每项在其阻断素数处都穷举了第二坐标。对 $`n=U^2+65498090924027`$ 且 $`U=\lfloor\sqrt n\rfloor=13043944807519977050`$ 另检验了 514 个含 $`U`$ 的多项式取值。所有这些是有限整数计算。全称命题的证据为文献和本轮纸面证明，尚无本项目的形式化或外部同行审读。[双向证书实算](../../verification/four-square-gram-certificate/results.json) · [圆锥阻断实算](../../verification/four-square-halfsize-factor/conic-results.json)
