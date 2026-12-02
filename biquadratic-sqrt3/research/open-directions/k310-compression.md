# 根号三、根号十域范数二十亿以内的五平方证明

**命题。** 在 $`K=\mathbb Q(\sqrt3,\sqrt{10})`$ 中，每个范数不超过 $`2\cdot10^9`$ 的非零整数平方和均有至多五项的表示。绝对迹至多 1000 使用 Dombek 注 2.4 的发表计算。以下处理范数有界而约化迹大于 1000 的全部代表。[Dombek，注 2.4](https://link.springer.com/article/10.1007/s10998-026-00720-1) · [程序及复跑入口](../../verification/k310-compression/check.py) · [运行输出](../../verification/k310-compression/results.json)

令 $`r=\sqrt3,\ s=\sqrt{10},\ h=(1+r)s/2`$，记 $`R=\mathbb Z[r]`$。由标准双二次整基 $`(1,r,s,h)`$ 及 $`rh=h+s`$，可取 $`(1,r,h,rh)`$ 为整基，且 $`h^2=10+5r`$。在半分子记法 $`\alpha=(a+br+cs+drs)/2`$ 中，整基坐标是
$$
 (a/2,b/2,(3d-c)/2,(c-d)/2).
$$
在模二的环中，$`r^2=1,\ h^2=r,\ (rh)^2=r`$，故平方像等于 $`1,r`$ 的张成空间。于是 $`a,b,c,d`$ 都须为偶数且 $`c\equiv d\bmod4`$。反之这些同余也保证平方模二。[相对整基的推导](../../papers/biquadratic-sums-of-squares/v2-authored/sections/03-bases.tex)

将目标乘以单位平方，使迹最小，再共轭使 $`b,c\ge0`$。沿用本域的最优迹约化界 $`a^4\le16\cdot1600\,N\alpha`$，得到 $`501\le a\le2674`$；在上述同余下只取偶数。全正性给出 $`3b^2,10c^2,30d^2\le a^2`$。对单位证书中的 24 个 $`u`$，将 $`u^2`$ 的半分子记为 $`(A,B,C,D)`$。各单位比较式为
$$
 (A-2)a+3Bb+10Cc+30Dd\ge0 .
$$
对 $`(b,c,d)`$ 固定的每一列，其限制为 $`a`$ 的下界。令 $`p=a^2+3b^2-10c^2-30d^2,\ q=2(ab-10cd)`$。全正性等价于 $`a>0,\ a^2>3b^2,\ p>0,\ p^2-3q^2>0`$，并有 $`16N\alpha=p^2-3q^2`$。在正锥内沿列递增 $`a`$，四个实嵌入同时增加，因此可以精确求列内范数合格的终点。所得 **5,390,486** 个非空列包括 **52,443,375** 个目标。[单位证书](../../verification/exceptional-frontier/results.json) · [列枚举](../../verification/k310-compression/cover.cpp)

令 $`x=(k+lr+ms+nrs)/2`$ 跑遍 $`k,l`$ 为偶数、$`m\equiv n\bmod2`$，且 $`k^2+3l^2+10m^2+30n^2\le2\cdot2674`$ 的整根，整平方的半分子为
$$
 \bigl((k^2+3l^2+10m^2+30n^2)/2,\ kl+10mn,\ km+3ln,\ kn+lm\bigr).
$$
把两个整平方的最后两坐标配到 $`(c,d)`$，设前两坐标之和为 $`(a_0,b_0)`$。若 $`a-a_0\ge0,\ (a-a_0)^2\ge3(b-b_0)^2,\ a\equiv a_0\bmod2,\ b\equiv b_0\bmod4`$，则全正或零的余项在 $`R`$ 内且 $`r`$ 系数为偶数。由单位约化及 $`P(R)=3`$，它有三平方表示，证明与根号十三域的余项引理相同。删去被支配的候选时要求两个坐标分别同余模 2 和模 4，以保留本域实际出现的两种 $`b_0\bmod4`$。同一列只需找到第一个通行的 $`a`$：此后允许的 $`a`$ 每增加 2，只给余项增加 1。以上方法覆盖 **52,436,999** 个目标。[余项引理](k313-compression.md) · [Krásenský、Raška、Sgallová，定理 3.1](https://arxiv.org/pdf/2105.08860)

余下的 **6,376** 个点各自取得三个 $`K`$ 中的整平方和两个 $`R`$ 中的整平方。原始证书逐行先列目标再列五根，均使用四维半分子坐标。验证器确认这些目标恰与列压缩的剩余列表一致，并在 $`(1,r,h,rh)`$ 整基下独立乘法逐个验证恒等式。因而上述有限区间没有遗漏的平方和目标。[逐根证书](../../verification/k310-compression/five-roots.txt) · [证书构造](../../verification/k310-compression/residual.cpp)
