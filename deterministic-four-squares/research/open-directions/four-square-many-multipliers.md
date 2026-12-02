# 每个奇输入的二平方乘子有多少

设 $`n>1`$ 为奇数。这里把 $`2nm-1=x^2+y^2`$ 的正奇数 $`m`$ 称为可用乘子。证书 $`(m,x,y)`$ 当场给出 $`x^2+y^2\equiv-1\bmod n`$，继而可由已有的确定性 Hurwitz 算法构造 $`n`$ 的四平方。此前的归约保证至少有一个 $`m\le n`$。这里计算较短区间中**互不相同的乘子数**。对已经给出 $`m`$ 的输入，从头构造 $`x,y`$ 的位成本仍需单独解决。[四平方搜索归约](four-square-uniform.md) · [模点到四平方](deterministic-next.md)

## 逐输入定理

设 $`0<\delta<1/2,\ \epsilon>0`$ 固定。对所有充分大的奇数 $`n`$，以及所有 $`n^{1/2+\delta}\le M\le n`$，有
$$
 B(n,M):=\#\{M/2<m\le M:\ m\text{ 奇},\ r_2(2nm-1)>0\}
 \gg_{\delta,\epsilon} \frac{M}{(\log n)^{\log 2+\epsilon}}.                 \tag{1}
$$
这里 $`r_2`$ 计有序带符号的整数表示，所有对数都是自然对数。用二阶矩还有带局部因子的界
$$
 B(n,M)\gg_\delta \frac{n}{\varphi(n)}\,\frac{M}{\log n}.                   \tag{2}
$$
这个逐输入范围还有下文的上下同阶估计 (6)。写 $`V=\sum_{p\mid n,\ p\equiv3(4)}1/p`$，则 $`B(n,M)\asymp_\delta M e^V/\sqrt{\log n}`$。因此每一充分大的奇输入都有可用乘子 $`m\le \lceil n^{1/2+\delta}\rceil`$，其中符合条件的乘子比例至少是 $`1/\sqrt{\log n}`$ 的固定倍数。等差数列中不同二平方数的分布及半维筛有 Iwaniec 的经典研究。本稿对所用区间从圆计数、筛下界及 Shiu 的定理给出推导，不作优先权判断。[Iwaniec，1976](https://www.impan.pl/en/publishing-house/journals-and-series/acta-arithmetica/all/29/1/100981/the-half-dimensional-sieve)

另有接近平方根的区间版本。对每个固定 $`A>0`$，在 $`X<n\le2X`$ 中除去 $`O_A(X/(\log X)^A)`$ 个奇数以后，(1)、(2) 对剩下的每个 $`n`$ 及所有 $`\sqrt n(\log n)^{2A+40}\le M\le n`$ 同时成立，隐含常数此时可依赖 $`A`$。例外集合只取决于 $`X,A`$。

## 模圆锥给出的一阶矩

令 $`q=4n,\ a=2n-1`$。则 $`(a,q)=1`$，而 $`k\equiv a\bmod q`$ 正好表示 $`k=2nm-1`$ 且 $`m`$ 为奇数。写 $`\chi=\chi_4,\ H=\prod_{p\mid n}(1-\chi(p)/p)`$。模 $`p`$ 的方程 $`u^2+v^2=-1`$ 有 $`p-\chi(p)`$ 个点。分裂时它是两个坐标之积为指定非零值，惰性时它是有限域扩张的范数纤维。每个模 $`p^e`$ 的解在升一层时有 $`p`$ 个提升，因为至少一个偏导为单位。模 4，目标 $`a`$ 为 1，一奇一偶的有序对共有 8 个。故 CRT 给出
$$
 \eta_a(4n):=\#\{(u,v)\bmod4n:u^2+v^2\equiv a\bmod4n\}=8nH.
$$

Tolev 的定理 (10) 对任意正 $`q`$ 及整数 $`a`$ 给出
$$
 \sum_{\substack{1\le k\le x\\ k\equiv a\ (q)}}r_2(k)
 =\frac{\pi x\,\eta_a(q)}{q^2}
 +O\!\big((\sqrt q+x^{1/3})(a,q)^{1/2}\tau(q)^4(\log x)^4\big).
$$
代入 $`x_1=nM-1,\ x_2=2nM-1`$ 并相减，得到
$$
 S_1:=\sum_{\substack{M/2<m\le M\\m\ {\rm odd}}}r_2(2nm-1)
 =\tfrac{\pi}{2}MH+
 O\!\big((\sqrt n+(nM)^{1/3})\tau(4n)^4(\log n)^4\big).                    \tag{3}
$$
由 $`\tau(4n)=n^{o(1)}`$，以及 $`H\ge\varphi(n)/n\gg (1+\log n)^{-1}`$，误差一致为 $`o(MH)`$；两个误差项相对 $`M`$ 的幂节省分别至少为 $`n^{-\delta}`$ 与 $`n^{-2\delta/3}`$。这里对 $`\varphi`$ 的粗界已足够，因为 $`n/\varphi(n)\le\zeta(2)\prod_{p\mid n}(1+1/p)\le\zeta(2)\sum_{d\le n}1/d`$。[Tolev，式 (2)、定理 (10)](https://arxiv.org/pdf/1106.3474)

说明接近平方根时的例外数。逐素数幂有 $`\tau(n)^4\le\tau_{16}(n)`$，其中 $`\tau_{16}`$ 计有序十六因子分拆。对于素数幂 $`p^e`$，四个 $`0,\ldots,e`$ 之间的指数 $`b_i`$ 决定一个弱组合：对四元集合的每个子集 $`S`$ 记录恰有多少个 $`1\le j\le e`$ 满足 $`\{i:b_i\ge j\}=S`$。这十六个数之和为 $`e`$，由它们能恢复每个 $`b_i`$。对前十五个因子求调和级数，得 $`\sum_{n\le2X}\tau_{16}(n)\le2X(1+\log(2X))^{15}`$。因此除去 $`O_A(X/(\log X)^A)`$ 个 $`n`$ 后，同时有 $`\tau(n)^4\le(\log X)^{A+15}`$。对奇数 $`\tau(4n)=3\tau(n)`$。剩余 $`n`$ 在 $`M\ge\sqrt n(\log n)^D,\ D=2A+40`$ 时，(3) 两个相对误差分别为 $`O_A((\log n)^{A+20-D})`$、$`O_A((\log n)^{A+20-2D/3})`$，均趋于零。

## 从表示个数到不同的乘子

取固定 $`0<t\le1,\ F_t(k)=(r_2(k)/4)^{1+t}`$。高斯整数分解给出 $`r_2/4=1*\chi_4`$。故 $`F_t`$ 是非负积性函数，$`F_t(p^j)\le(j+1)^{1+t}\le 4^j`$ 且 $`F_t(k)\le\tau(k)^2\ll_\eta k^\eta`$ 对每个 $`\eta>0`$ 成立。对 $`p\equiv1\bmod4`$ 有 $`F_t(p)=2^{1+t}`$，对 $`p\equiv3\bmod4`$ 有 $`F_t(p)=0`$。

在上述区间 $`(x_1,x_2]`$ 的既约模类 $`a\bmod q`$ 应用 Shiu 的定理。记 $`x=x_2,\ y=x_2-x_1=nM`$，则 $`y\asymp x,\ q=4n<y^{3/4}`$ 对上述两种范围都成立，所以可固定其参数 $`\alpha=\kappa=1/4`$（$`x^\kappa\le y,\ q<y^{1-\alpha}`$）。右端为
$$
 \ll_t \frac{y}{\varphi(q)\log x}
   \exp\!\left(\sum_{\substack{p\le x\\p\nmid q}}\frac{F_t(p)}p\right).
$$
令 $`U=\sum_{p\mid n,\ p\equiv1(4)}1/p,\ V=\sum_{p\mid n,\ p\equiv3(4)}1/p`$。由固定模 4 的素数倒数和 $`\sum_{p\le x,\ p\equiv1(4)}1/p=\tfrac12\log\log x+O(1)`$，并且每个 $`p\mid n`$ 都不超过 $`x`$，得
$$
 S_{1+t}:=\sum_{\substack{M/2<m\le M\\m\ {\rm odd}}}r_2(2nm-1)^{1+t}
 \ll_t M\,\frac{n}{\varphi(n)}
       (\log n)^{2^t-1}\exp(-2^{1+t}U).                                      \tag{4}
$$
$`\varphi(4n)=2\varphi(n)`$ 的常数因子已吸收。此步保留了 Shiu 定理排除 $`p\mid q`$ 的条件。[Shiu，原始定理](https://geodesic.mathdoc.fr/item/JRAM_1980__313_152201/) · [Wright，定理 1.1 的完整条件](https://arxiv.org/pdf/2508.17217)

Hölder 不等式给 $`B(n,M)\ge (S_1^{1+t}/S_{1+t})^{1/t}`$。使用 (3)、(4) 及 $`\log H=-U+V+O(1),\ \log(n/\varphi(n))=U+V+O(1)`$，得更细的界
$$
 B(n,M)\gg_t \frac{M}{(\log n)^{(2^t-1)/t}}
     \exp\!\left(\frac{2^{1+t}-2-t}{t}U+V\right) .                           \tag{5}
$$
该式在 $`S_1\gg MH`$ 的两个已证范围内使用。展开中的误差有统一界，因为 $`\sum_p p^{-2}<\infty`$。在 $`t=1`$ 时指数为 $`U+V`$，从而得到 (2)。其余 $`0<t\le1`$ 时 $`2^{1+t}\ge 2+2t\log 2>2+t`$，故可以去掉正的局部增益。最后 $`\lim_{t\downarrow0}(2^t-1)/t=\log 2`$，对每个给定 $`\epsilon>0`$ 先选取一个固定的 $`t>0`$ 即得 (1)。这个推导保留了 $`\epsilon`$ 损失。

## 逐输入计数的上下同阶估计

在 $`n^{1/2+\delta}\le M\le n`$ 内，精确到常数因子的答案是
$$
  B(n,M)\asymp_\delta
     \frac{M}{\sqrt{\log n}}\,
     \exp\!\left(\sum_{\substack{p\mid n\\p\equiv3(4)}}\frac1p\right).       \tag{6}
$$
证明下界时，在高斯整数中对每个小分裂素数只筛一侧的素因子。这能同时控制还剩多少整点以及同一范数被计数多少次。

设 $`\mathcal A`$ 为 $`x_1<N(\alpha)\le x_2,\ N(\alpha)\equiv a\bmod q`$ 的全部高斯整点，其中 $`N(x+iy)=x^2+y^2`$，沿用 (3) 的 $`q,a,x_1,x_2`$。对每个 $`p\equiv1\bmod4,\ p\nmid n`$，固定一枚范数为 $`p`$ 的高斯素元 $`\pi_p`$。这一步定义计数集合，无须在搜索算法中生成这些素元。对任何仅含这些素数的平方自由 $`d`$，记 $`\pi_d=\prod_{p\mid d}\pi_p`$，以 $`\mathcal A_d`$ 表示其中满足 $`\pi_d\mid\alpha`$ 的整点。令 $`\alpha=\pi_d\beta`$，就得到确切双射
$$
 \#\mathcal A_d
 =\sum_{\substack{x_1/d<k\le x_2/d\\k\equiv ad^{-1}\ (q)}}r_2(k)
 =\frac{D_0}{d}+R_d,\qquad D_0=\frac{\pi MH}{2}.
$$
因为 $`d\equiv1\bmod4`$ 且 $`(d,q)=1`$，相乘后的模 4 目标仍为 1；对每个奇 $`p\mid n`$，任意单位目标的范数纤维一样大。故 $`\eta_{ad^{-1}}(q)=\eta_a(q)`$，Tolev 定理同时给出
$$
 R_d\ll\big(\sqrt n+(nM/d)^{1/3}\big)\tau(4n)^4(\log n)^4 .                 \tag{7}
$$

取 $`D=n^{\delta/4}`$，并取 $`z=D^{1/s}`$，其中 $`s`$ 为足够大的绝对常数。筛掉每个 $`p<z,\ p\equiv1\bmod4,\ p\nmid n`$ 所对应的事件 $`\pi_p\mid\alpha`$。平方自由交集正是 $`\mathcal A_d`$，筛密度 $`g(p)=1/p`$。基本筛引理的下界权支于 $`d\le D`$，绝对值至多 1，且对固定足够大的 $`s`$，主项至少为
$$
 \tfrac12 D_0 \prod_{\substack{p<z,\ p\equiv1(4)\\p\nmid n}}(1-1/p).
$$
可用一维的筛维数上界。任意 $`2\le w\le v`$ 之间的逆局部因子乘积至多为所有素数的 $`\prod_{w\le p<v}(1-1/p)^{-1}\le (\log v/\log w)(1+O(1/\log w))`$，由带误差的 Mertens 乘积公式得出，常数与 $`n`$ 无关。这满足所引基本引理的维数一假设。把每个整点贴上所有满足 $`\pi_p\mid\alpha`$ 的被筛素数之积，也可直接套用普通整数上的除数筛权。所有余项的绝对值之和至多为
$$
 D\,n^{o(1)}(\sqrt n+(nM)^{1/3})=o_\delta(MH/\sqrt{\log n}).
$$
这里用 $`M\ge n^{1/2+\delta}`$ 分别在 $`D\sqrt n/M`$ 和 $`D(nM)^{1/3}/M`$ 中得到 $`n^{-3\delta/4}`$ 和 $`n^{-5\delta/12}`$ 的节省。固定模 4 的素数倒数和给出上式主项的筛乘积 $`\asymp_\delta e^U/\sqrt{\log n}`$。在 $`U`$ 中补入 $`p\mid n,\ p\ge z`$ 只改变有界因子，因为这类素数至多有 $`\log n/\log z=4s/\delta`$ 个。由 $`He^U\asymp e^V`$，幸存整点总数至少是 (6) 右端的常数倍。[Friedlander–Iwaniec，《Opera de Cribro》，引理 6.11 的应用形式见定理 2.2](https://www.cambridge.org/core/journals/forum-of-mathematics-sigma/article/superscars-for-arithmetic-point-scatters-ii/3CCB969E058792C1803466AE0EF29136)

固定某个出现的 $`k=N(\alpha)\le2n^2`$。高斯整数的唯一分解说明，除去四个单位，范数为 $`k`$ 的整点由对每个分裂素数 $`p^e\Vert k`$ 选择两侧的重数 $`(h,e-h)`$ 唯一确定。惰性素因子有固定重数，而因子 2 也没有两侧选择。$`k`$ 与 $`n`$ 互素；对 $`p<z`$ 的分裂素数，幸存条件迫使 $`\pi_p`$ 一侧的重数为零。故每个范数贡献的幸存整点数至多
$$
 4\prod_{\substack{p^e\Vert k\\p\ge z,\ p\equiv1(4)}}(e+1)
 \le4\,2^{\log(2n^2)/\log z}=O_\delta(1).
$$
这将整点下界转为不同乘子的下界。

为证匹配的上界，在 (4) 所用的同一区间把 Shiu 的函数改为 $`{\bf1}_{r_2(k)>0}`$。它是非负积性函数，在分裂素数上等于 1，在惰性素数上为 0，而 2 整除模数。定理的上界是 $`\ll M(n/\varphi(n))e^{-U}/\sqrt{\log n}`$，由 $`\log(n/\varphi(n))=U+V+O(1)`$ 得 (6)。对于接近平方根的对数窗口，已证下界是 (1)、(2)；(6) 的高斯整点筛使用了固定 $`\delta>0`$ 给出的幂节省。

对二平方可表示整数在等差数列中的分布，Iwaniec 已给出半维筛的渐近公式；其局部因子与 (6) 中的 $`e^V`$ 同阶。原文误差含 $`(\log q/\log x)^{1/5}`$，在这里 $`q=4n,\ x\asymp nM`$ 的固定幂次尺度并不趋零。式 (6) 保留的是这个逐模数区间内的常数因子上下界。未据此认定全球优先权。[Iwaniec，1976，第 70、73 页](https://matwbn.icm.edu.pl/ksiazki/aa/aa29/aa2914.pdf)

## 对候选表与搜索成本的含义

令 $`L`$ 为位长，固定 $`0<\delta<1/2`$，取公共上限 $`M=\lceil2^{(1/2+\delta)L}\rceil`$。当 $`L`$ 充分大，所有 $`L`$ 位奇 $`n`$ 都满足定理范围。独立均匀选择 $`(M/2,M]`$ 中的奇数，由 (6)，单次选中可用乘子的概率对每个输入至少为 $`c_\delta/\sqrt L`$。固定一个输入，抽 $`O_{\delta,A}(\sqrt L\log L)`$ 次可使其全失概率至多 $`L^{-A}`$。在同一位长抽 $`C_\delta L^{3/2}`$ 次，取常数足够大，每个 $`n`$ 的全失概率小于 $`2^{-L}`$，再对该位长的奇数取并集。因此**每个位长存在一张共用的多项式规模乘子表**，逐个输入都含一个二平方可表示的候选。每项有 $`O(L)`$ 位。有限个短位长可直接选用 $`1,\ldots,2^{L}-1`$ 中全部奇数并对每项限制 $`m\le n`$。

这个存在结论所缺的两个算法环节是，在统一的确定性多项式时间生成适用的表，以及在其中实际构造某个 $`2nm-1`$ 的二平方证书。检验证书只需两次平方、一次加法和一次比较，位成本为 $`L^{O(1)}`$。即使有表作为建议串，按表构造候选整数本身也没有给出坐标。给定候选的完整因数分解属于额外输入，本结论没有在算法中调用它。随机试乘子的成功率只计算可表示性，项目已有的全输入严格均匀四平方采样器另有独立的构造与期望成本证明。[全输入均匀采样器](four-squares.md)

## 连续试小乘子的限制

设 $`\mu(n)`$ 为最小可用乘子。则
$$
 \limsup_{\substack{n\to\infty\\ n\ {\rm odd}}}\frac{\mu(n)}{\log n}\ge1 .
$$
构造所用的二平方局部障碍与 Richards 及 Dietmann–Elsholtz–Kalmynin–Konyagin–Maynard 对整数平移空档使用的奇数阶素因子方法有关。这里改变的是乘在 $`m`$ 前面的输入 $`n`$。[Dietmann 等，第 2、4 节](https://www.math.tugraz.at/~elsholtz/WWW/papers/papers77large54.pdf)

给定大整数 $`K`$，令 $`Y=2K+1,\ W=Y/(\log Y)^{1/4}`$。对各 $`p\equiv3\bmod4,\ p\le Y`$，若 $`p\le W`$ 就取 $`p^{1+\lfloor\log_pY\rfloor}`$，其余仅取 $`p`$。各项乘积记作 $`Q`$。固定模 4 的素数定理给出 $`\sum_{p\le Y,\ p\equiv3(4)}\log p\sim Y/2`$；小素数的额外幂对数至多为 $`\pi(W)\log Y=O(W)=o(Y)`$。取 $`n=2jQ-1`$，其中 $`1\le j\le Y^2`$。对所有这些 $`j`$ 一致有 $`\log n\sim Y/2\sim K`$。

奇数 $`1\le m\le K`$ 满足 $`2m+1\equiv3\bmod4`$，至少有一个 $`p\equiv3\bmod4`$ 在 $`2m+1`$ 中有奇数阶 $`e`$。若 $`p\le W`$，则 $`2nm-1=4jmQ-(2m+1)`$ 中这个素数的阶仍恰为 $`e`$。若 $`p>W`$，因 $`W^2>Y`$ 有 $`e=1`$。条件 $`p^2\mid 2nm-1`$ 关于 $`j`$ 只排除一个模 $`p`$ 剩余类，因为 $`p\nmid m Q/p`$（此处乘积为 $`m\cdot(Q/p)`$）。对每个这样的 $`p`$，符合 $`p\mid 2m+1`$ 的 $`m`$ 至多 $`K/W+1`$ 个。因此在 $`1,\ldots,Y^2`$ 中，被某一对 $`(m,p)`$ 排除的 $`j`$ 比例至多
$$
 \pi(Y)(K/W+1)(1/W+1/Y^2)=o(1).
$$
选一个剩下的 $`j`$，则每个考察的 $`m`$ 都留有奇数阶的惰性素因子，故均无二平方表示。由于 $`K\to\infty`$，得到所称下界。这只限制按数值顺序试出的二平方乘子；选离散的大值、用三个平方或寻找别的模点均不在该下界的量词内。

## 可复算的整数检查

为复核 (6) 的范数缩放，在 $`3\le n\le41`$ 的奇数上从 $`2+i,3+2i,4+i,5+2i`$ 中选取范数与 $`n`$ 互素的筛方向。枚举全部高斯整点，核对 256 个筛事件交集与除以 $`\pi_d`$ 后独立计算的表示数，并核查 120 个范数的幸存表示数。所有区间共留下 580 个整点。

程序对 $`3\le n\le511`$ 的 255 个奇输入，用整点枚举和独立的素因数分解公式逐一比较 32,895 个候选的 $`r_2`$。其中 16,821 个乘子可用。另核对 765 个区间的支集及矩，并用平方重数的循环卷积与局部公式 $`8nH`$ 比较。在 $`K=3,15,63,255`$ 上生成的前缀反例依次有 7、39、147、598 位，每个奇乘子都核验了一个奇数阶惰性素因子。为用整数判定，程序在分大小素数时把 $`\log Y`$ 换为 $`Y`$ 的二进制位长，这只改变分界 $`W`$ 的常数因子。运行输出保留可复算样例及枚举行的 SHA-256。渐近界来自上述证明。[核验程序](../../verification/four-square-deterministic-coverage/multipliers.py) · [运行证书](../../verification/four-square-deterministic-coverage/multiplier-results.json)
