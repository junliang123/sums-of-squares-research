# 根号三、根号十三域范数五亿以内的五平方证明

**命题。** $`K=\mathbb Q(r,s)`$，其中 $`r=\sqrt3,\ s=\sqrt{13}`$。每个非零整数平方和 $`\alpha`$ 若 $`N\alpha\le500\,000\,000`$，就有至多五项的表示。此命题使用 Dombek 注 2.4 对绝对迹至多 1000 的平方和的发表计算。余下区间由以下精确整数程序覆盖。[Dombek，注 2.4](https://link.springer.com/article/10.1007/s10998-026-00720-1) · [有限核验入口](../../verification/k313-compression/check.py) · [运行记录](../../verification/k313-compression/results.json)

## 代表及端点

设 $`w=(1+s)/2`$。两二次子域的判别式为 12 和 13，互素，故其整基的乘积 $`1,r,w,rw`$ 为 $`K`$ 的整基。以下四元组表示 $`(a+br+cs+drs)/2`$，其整基坐标是 $`((a-c)/2,(b-d)/2,c,d)`$。在模二的环中 $`r^2=1,\ w^2=w+1`$，Frobenius 的像恰是 $`1,w`$ 的张成空间。整数平方和必须满足
$$
 a\equiv c\pmod2,\qquad d\equiv0\pmod2,\qquad b\equiv d\pmod4 .
$$

在单位平方轨道中选取绝对迹最小的元素，再用 Galois 作用使 $`b,c\ge0`$。约化性质也随共轭保持。若 $`2a\le1000`$ 用上述发表计算。其余候选满足 $`501\le a\le2156`$，其中上端由已经证明的 $`a^4\le16\cdot2704\,N\alpha`$ 得到。全正性蕴含 $`3b^2,13c^2,39d^2\le a^2`$。对旧证书的 14 个实际单位 $`u`$，代入 $`\operatorname{Tr}(\alpha u^2)\ge\operatorname{Tr}(\alpha)`$。若 $`u^2=(A+Br+Cs+Drs)/2`$，即要求
$$
 (A-2)a+3Bb+13Cc+39Dd\ge0 .
$$
各 $`A>2`$，故对固定 $`(b,c,d)`$ 得到 $`a`$ 的下界。只需这些已核对的不等式为必要条件。[单位约化及范数界](exceptional-frontier.md) · [单位列表](../../verification/exceptional-frontier/results.json)

写 $`p=a^2+3b^2-13c^2-39d^2,\ q=2(ab-13cd)`$。相对范数给出 $`16N\alpha=p^2-3q^2`$。全正性等价于 $`a>0,\ a^2>3b^2,\ p>0,\ p^2>3q^2`$，这是在 $`r`$ 的两个实嵌入上分别比较两个 $`s`$-共轭的和与积。沿固定 $`(b,c,d)`$ 的列递增 $`a`$ 会同时增大四个嵌入。进入正锥后，范数严格增加；据此用整数二分查找最后一个范数可取的 $`a`$。保留所有符合上述条件的点，共 **1,729,364** 个非空列，合计 **11,252,020** 个候选。

## 每列的表示

根据 $`\operatorname{Tr}(x^2)\le 2\cdot2156`$，列出整根 $`x=(h+ir+js+krs)/2`$ 的平方，其半分子为
$$
 \bigl((h^2+3i^2+13j^2+39k^2)/2,\ hi+13jk,\ hj+3ik,\ hk+ij\bigr).
$$
固定后两个坐标的和 $`(c,d)`$，配对两个整平方，记录它们的前两个坐标和 $`(a_0,b_0)`$。若
$$
 a-a_0\ge0,\quad (a-a_0)^2\ge3(b-b_0)^2,\quad
 a-a_0\equiv0\bmod2,\quad b-b_0\equiv0\bmod4 ,
$$
余项 $`\gamma=(a-a_0+(b-b_0)r)/2`$ 在 $`R=\mathbb Z[r]`$ 中为零或全正，且 $`r`$ 系数为偶数。这样的元素有三平方表示。事实上，对 $`A+2Br`$ 乘单位平方使 $`A`$ 极小，再同乘 $`(2\pm r)^2`$ 比较得 $`A\ge4|B|`$。它可写成 $`|B|`$ 个 $`(1+\operatorname{sgn}(B)r)^2`$ 与 $`A-4|B|`$ 个 1 的和；用已知 $`P(R)=3`$ 即可。[Krásenský、Raška、Sgallová，定理 3.1](https://arxiv.org/pdf/2105.08860)

对同一列，首次通过上述检验的点固定一对平方后，该列所有更大的允许 $`a`$ 均通过，因为余项只增加非负有理整数。为减少配对，按两个 $`r`$ 嵌入同时较小的点删去被支配的候选；保留下来的每一个点都来自实际整平方或其二项和。该检验覆盖 **11,250,568** 个点。[列枚举及二项表示检查](../../verification/k313-compression/cover.cpp)

剩余 **1,452** 个点各有显式五根。程序取三个 $`K`$ 中的整平方，再查余项能否分解为 $`R`$ 中的两平方。文件每行先给目标，随后列出五个根，各占四个半分子坐标。Python 验证器确认目标逐行对应全部剩余点，把根转换为整基坐标，再以 $`r^2=3,\ w^2=w+3`$ 逐项乘法独立检查五平方恒等式。这完成所声明范数段的覆盖。[全部余项目标及五根](../../verification/k313-compression/five-roots.txt) · [证书搜索](../../verification/k313-compression/residual.cpp) · [整基核验及源文件摘要](../../verification/k313-compression/results.json)
