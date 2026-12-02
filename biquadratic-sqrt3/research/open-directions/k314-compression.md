# 根号三、根号十四域范数五十亿以内的五平方证明

**命题。** 在 $`K=\mathbb Q(r,s),\ r=\sqrt3,\ s=\sqrt{14}`$ 中，每个范数不超过 $`5\cdot10^9`$ 的非零整数平方和都有至多五项的表示。绝对迹至多 1000 采用 Dombek 注 2.4 的发表穷举。大于该迹的部分有如下完整整数证书。[Dombek，注 2.4](https://link.springer.com/article/10.1007/s10998-026-00720-1) · [复跑入口](../../verification/k314-compression/check.py) · [实际输出](../../verification/k314-compression/results.json)

写 $`h=(1+r)s/2`$。与根号十域相同，$`1,r,h,rh`$ 是整基，$`h^2=14+7r`$。以 $`(a+br+cs+drs)/2`$ 表示整元时，基坐标为 $`(a/2,b/2,(3d-c)/2,(c-d)/2)`$。模二的平方像由 $`1,r`$ 张成，故平方和的四个半分子都是偶数，且 $`c\equiv d\bmod4`$。乘单位平方使迹最小，并用共轭使 $`b,c\ge0`$。沿用本域的单位约化界
$$
 169a^4\le16\cdot200704\,N\alpha.
$$
由此得到 $`501\le a\le3122`$。同时 $`3b^2,14c^2,42d^2\le a^2`$。[相对整基](../../papers/biquadratic-sums-of-squares/v2-authored/sections/03-bases.tex) · [迹约化及本域的极值](exceptional-frontier.md)

对表中的 22 个单位 $`u`$，若平方的半分子为 $`(A,B,C,D)`$，要求 $`(A-2)a+3Bb+14Cc+42Dd\ge0`$。对固定 $`(b,c,d)`$，以这些条件和同余确定 $`a`$ 的下端，再以正性和范数决定首末可取点。令 $`p=a^2+3b^2-14c^2-42d^2,\ q=2(ab-14cd)`$。全正条件为 $`a>0,\ a^2>3b^2,\ p>0,\ p^2>3q^2`$，且 $`16N\alpha=p^2-3q^2`$，在正锥的每列严格增加。这枚举 **7,629,419** 个非空列，合计 **101,812,750** 个目标。[本域单位及常数](../../verification/exceptional-frontier/results.json) · [共用列枚举程序](../../verification/k310-compression/cover.cpp)

对整根 $`(k+lr+ms+nrs)/2`$ 取 $`k,l`$ 偶、$`m\equiv n\bmod2`$，其平方的半分子为
$$
 \bigl((k^2+3l^2+14m^2+42n^2)/2,\ kl+14mn,\ km+3ln,\ kn+lm\bigr).
$$
平方的允许迹至多 $`2\cdot3122`$。与根号十域的列压缩相同，对同样的 $`(c,d)`$ 保留两种 $`b\bmod4`$ 中的部分和，优先用两平方及 $`\mathbb Z[\sqrt3]`$ 中的全正或零、根式系数为偶的余项。这种余项至多需要三平方。沿列成立后，每次把 $`a`$ 增加 2 只会给该余项增加 1。此法覆盖 **101,806,123** 个点。余下 **6,627** 个点逐一附上五个整根，并用 $`h^2=14+7r`$ 在整基中重新乘开，所有恒等式成立。于是整个范数段得证。[列内整除条件及三平方引理](k310-compression.md) · [全部剩余点的五根](../../verification/k314-compression/five-roots.txt) · [核验摘要](../../verification/k314-compression/results.json)
