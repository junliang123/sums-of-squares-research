# 整数四平方构造历次复核摘录

本记录按结果列出项目内部的证明复核与有限核验。各节取自同一期研究记录中有关整数四平方的部分。

## 所有正整数上的严格均匀采样

- 主审复核了指数格的唯一行基、对每个格相同的单轮质量、奇素数幂上的高斯单位范数提升、由行子模到四元数左理想的双向对应，以及偶数层 $`1+i`$ 的可整除性。即使分裂参数分布有偏，对每套固定分裂参数，条件输出都严格均匀。期望耗时证明只需固定模 4 的素数定理和精确的整数随机位，涵盖含重复素因子的模数。[数学与复杂度推导](../../research/open-directions/four-squares.md)
- 对 $`n=1,\ldots,128`$ 比对所有格对应的表示与直接坐标枚举，同时核对相同的有理概率。共有 6,729 个格轨道、80,856 个有序带符号表示。另对 12 个输入实际调用程序 48 次，最大输入为一个 254 位平方数。一般确定性算法仍是相邻的文献问题。[运行输出](../../verification/four-square-lattices/results.json) · [Pollack–Treviño §5](https://math.colgate.edu/~integers/sjs15/sjs15.pdf) · [Bürgisser 等，Remark 6.11](https://drops.dagstuhl.de/storage/00lipics/lipics-vol300-ccc2024/LIPIcs.CCC.2024.14/LIPIcs.CCC.2024.14.pdf)

## 从四平方到奇模圆锥及其逆向归约

- 对原始表示，任一奇素因子至少在三个候选分母之一处可逆。用 gcd 取全部相关素数幂，再由 CRT 合并高斯商。对非原始表示，剩下的互素余部必为平方，只需在平方根上递归；同时乘 $`1+\epsilon/2`$ 的升幂误差为 $`\epsilon^2(3+\epsilon)/4`$。黑箱调用次数为 $`O(1+\log\log n)`$。
- 给定 $`p-1\mid E`$ 对所有 $`p\mid n`$ 成立时，$`nE`$ 同时消去所有相关单位群的幂。按 Bumby 的下降法处理单位，遇到非平凡平方根或非单位时按素数支撑分解；递归中子模数乘积不超过父模数，故总位成本多项式。对 Carmichael 输入可直接用 $`E=n-1`$。这一步在一般 $`n`$ 上没有保证，程序在 $`n=15`$ 可报告失败。[证明和方法归属](../../research/open-directions/deterministic-next.md)
- 检查反向归约的 162,216 个有序带符号表示和前向归约的 1,507 个模点，另有全部 43 个不超过一百万的 Carmichael 数、一个 503 位的给定指数样例和平方黑箱的九层查询。输入和输出以及实际调用的脚本摘要均见精确结果。[实现核验](../../verification/deterministic-four-squares/results.json)

## 指数充分条件及可保证的输入密度

复核了指数充分条件与潜在失败的区别。若 $`\operatorname{rad}(\varphi(n))\mid n-1`$，用 $`E=(n-1)^L`$ 可补齐所需幂次，位长关于输入位长 $`L`$ 为多项式；McNew–Wright 给出该类中无穷多个非 Carmichael 半素数。[原论文](https://www.nathanmcnew.com/radimichael.pdf)

对预先按位长给定的整系数多项式族，独立检查了模 $`q`$ 根数、光滑数的 Rankin 估计、素数倒数和、与 $`p-1`$ 大素因子相关的计数，以及下界取小余因子时的大素因子唯一性。允许对取到的素因子任意增加幂次。满足全部指数条件的输入数有最优阶上限 $`O_A(X\log\log X/\log X)`$。该定理不决定其他算法的表现，即使同一算法也可能在缺少该充分条件时提前得到模点。有限检查取四个完整奇数位长区间，10、13、16、19 位保证子族分别有 151、1,024、6,737、47,459 个输入。渐近估计依赖数学推导。[定理与条件](../../research/open-directions/four-square-frontier.md) · [实跑记录](../../verification/four-square-frontier/results.json)

## 多项式上的模解和整特化

核对了从 Hamilton 代数的分歧处得到固定多项式的判据，以及先提升简单模根、再约去共同分母和按素数支撑分组求逆的过程。对变动的二次多项式 $`T^2+2n-1`$，给定有理模点后均能统一特化；在输入位长的确定性多项式时间内生成该模点仍待解决。复跑 210 个坏分母模根及 155 个四次多项式奇因子输入，全部还原为整四平方并检验等式。[构造证明](../../research/open-directions/four-square-construct.md) · [运行输出](../../verification/four-square-construct/results.json)

## 二平方乘子与相邻坐标构造

把有理三平方解反射下降到整数时，公分母每步至多保留原值的四分之三。固定奇输入 $`n`$ 时，$`2n-1`$ 的三平方对应一对坐标相差一的四平方。允许选择奇数 $`m\le n`$ 时，模圆锥点的奇偶提升给出一侧归约，分母按互素部分拆分给出另一侧。对 $`d\equiv1\bmod4`$，短检索的下界用等差数列素数定理给一阶矩，上界筛限定二阶矩；所得正比例只涉及在区间中成功的输入。已运行 1,500 次有理下降、1,856 个模点归约和小区间的完整计数。经典三平方方法和既有的随机及条件算法保留文献归属。[证明和来源](../../research/open-directions/four-square-uniform.md) · [运行记录](../../verification/four-square-uniform/results.json)

## 近平方窗口的密度一覆盖

核对近平方候选 $`2n-1-(\lfloor\sqrt{2n-1}\rfloor-j)^2`$ 的取值、素数命中后的相邻坐标恒等式，以及带权素数一阶、二阶矩的量词。对每个固定 $`B>0`$，算法可选相应多项式位预算，使充分大的 $`(X,2X]`$ 中只有 $`O_B(X/(\log X)^B)`$ 个奇输入可能无输出。证明仅用近平方窗口的素数分布估计，无需引入 GRH。位长为 $`L`$ 时还证明了覆盖全部奇输入的 $`O(L^{3/2})`$ 项乘子表存在。统一生成表、以及在候选处构造二平方坐标，均待证明。既有普通四平方正比例结果及经 Prachar 得到的密度一路线归于文献。[近平方算法](../../research/open-directions/four-square-near-square.md) · [乘子表及其证明](../../research/open-directions/four-square-many-multipliers.md) · [Pollack–Treviño 第 5 节](https://math.colgate.edu/~integers/sjs15/sjs15.pdf#page=14)

从源码重新运行近平方、乘子、稀疏移位、正负指数四套程序，四份 JSON 逐字段与存档一致。覆盖 93,557 个近平方素数证书、32,895 个小乘子候选以及 1 至 1,024 的端到端检验。独立枚举得到同样的 16,821 个二平方乘子。对 $`n=43`$，单独的近平方分支确实返回预算耗尽，另一分支给出四平方。有限测试只检查实现。[本方向审读与复现入口](four-square-deterministic-coverage.md)

## 半位长分解归约和 Gram 证书

对每个 $`L`$ 位正整数 $`n`$，可以确定性地取一个近平方余数 $`0<d<4\sqrt n`$。只需至多一次对 $`d`$ 的完整分解，其余步骤在 $`L^{O(1)}`$ 位操作内构造四个坐标。若 $`F(k)`$ 是对至多 $`k`$ 位数的确定性分解成本，上界为 $`F(\lceil L/2\rceil+2)+L^{O(1)}`$。已核对小辅助素数所用的 Bach–Sorenson 界及其在阿贝尔扩张中对 Dirichlet GRH 的依赖。验收引用外部核验记录，未在本项目重建该 Lean 证明。已知分解时的三平方构造、格方法和近平方检索均有文献先例。[完整归约](../../research/open-directions/four-square-halfsize-factor.md) · [Bach–Sorenson 定理 5.1](https://doi.org/10.1090/S0025-5718-96-00763-6) · [Dirichlet GRH 核验记录](https://math.mit.edu/~drew/shortgrh/) · [Pollack–Schorn](https://doi.org/10.1090/mcom/3349)

本轮另证明短 Gram 证书与三平方坐标可双向构造。对预先指定的余数，分解这一步可编码任意奇数的分解；普通四平方算法可以另选坐标，现有论证未推出普通四平方与整数分解等价。还缺少对一切输入在多项式位时间内找到分解、证书或其他表示的方法。程序采用试除，已检查 $`1\le n\le10\,000`$ 的每个输入、207 个额外平方自由核以及 2,196 个带符号三元组的证书往返。[证书定理](../../research/open-directions/four-square-gram-certificate.md) · [本方向审读与实算](four-square-halfsize-factor.md)
