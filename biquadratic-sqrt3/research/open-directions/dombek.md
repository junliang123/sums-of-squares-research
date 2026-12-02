# 含 √3 的双二次数域中六平方的下界

## 问题与结论

Daniel Dombek 在 Remark 3.9 明确提出，对全部 $`s>14`$ 的 $`K_{3,s}`$ 证明 $`P(\mathcal O_{K_{3,s}})\ge6`$。约定 $`s`$ 为平方自由正整数且 $`3\nmid s`$，$`K_{3,s}=\mathbb Q(\sqrt3,\sqrt s)`$，用 $`P`$ 表示整数环中的 Pythagoras 数。下文给出这一分支的证明草案。[Dombek，Remark 3.9、Propositions 3.10–3.12 及 §4](https://link.springer.com/article/10.1007/s10998-026-00720-1)

**定理。** 每个上述 $`s>14`$ 均满足 $`P(\mathcal O_{K_{3,s}})\ge6`$。其中 $`s\ge400`$ 全部由同一估计覆盖。在 $`14<s<400`$ 内有 174 个允许参数，Dombek 已发表的三个命题覆盖 169 个，另五个各有一行精确证书。

## 行列式与奇偶性

记 $`r=\sqrt3,\ R=\mathbb Z[r]`$。将项目既有二元型的两个变量互换，记

$$
 G(X,Y)=AX^2+2BXY+CY^2,\qquad
 (A,B,C)=(10+2r,5+r,7+2r),\qquad D=AC-B^2=54+24r.
$$

原六平方构造来自 Dombek 的 Proposition 3.10。原型的六平方恒等式与五个 $`R`$-线性型的平方不可能表示它的完整证明见[署名稿第 2 节](../../papers/biquadratic-sums-of-squares/v2-authored/sections/02-gram.tex)。互换变量是 $`R`$ 上可逆的，故 $`G`$ 的最短线性型平方表示仍为六项。所用相对整基已在[署名稿第 3 节](../../papers/biquadratic-sums-of-squares/v2-authored/sections/03-bases.tex)中由标准绝对整基推出。Gram 半正定区间与双嵌入平移的既有方法见 [Kala、Kim、Lee，Lemmas 4.2、5.1 及 Proposition 5.2](https://arxiv.org/abs/2407.20781)。

按 $`s\bmod4=1,3,2`$ 依次取
$$
 \eta=(1+\sqrt s)/2,\quad (r+\sqrt s)/2,\quad (1+r)\sqrt s/2 .
$$
任取 $`u\in R`$ 令 $`\theta=\eta+u`$，则 $`\mathcal O_K=R\oplus R\theta`$。写 $`\theta^2=T\theta+k`$。若 $`G(1,\theta)=\sum(a_i+b_i\theta)^2`$，令 $`(U,W,V)=(\sum a_i^2,\sum a_ib_i,\sum b_i^2)`$，$`\Delta=V-C`$。比较整基系数得
$$
 U=A-k\Delta,\qquad W=B-T\Delta/2,\qquad V=C+\Delta .
$$

所有同余以下都在 $`R/2R`$ 中计算。平方的 $`r`$ 系数是偶数。由于 $`A,C`$ 的 $`r`$ 系数也是偶数，$`\Delta`$ 和 $`U-A`$ 均有偶 $`r`$ 系数。若 $`s`$ 为奇数，则 $`T`$ 模 2 等于 $`1`$ 或 $`r`$，后者由 $`r^2=3\equiv1`$ 知为单位。由 $`T\Delta=2(B-W)`$ 得 $`\Delta\in2R`$。若 $`s`$ 为偶数，则 $`s\equiv2\bmod4`$，$`k=s+(s/2)r-u^2`$ 有奇 $`r`$ 系数。模 2 写 $`\Delta=x`$，$`x\in\mathbb F_2`$，则 $`k\Delta=A-U`$ 的 $`r`$ 系数是 $`x`$，又必须是 0。故两种情形均有
$$
 \Delta=2(p+qr),\qquad p,q\in\mathbb Z.
$$

在每个实嵌入分别去掉嵌入记号，设 $`\theta`$ 的两像为 $`c\pm d`$，$`d>0`$。于是 $`T=2c,\ k=d^2-c^2`$。表示的 Gram 矩阵半正定，故
$$
 0\le UV-W^2=f(\Delta),\quad
 f(t)=D+Et-d^2t^2,\quad E=A-kC+BT=\frac DC+C\big((c+B/C)^2-d^2\big).
$$
两个嵌入下 $`D>0`$，因此 $`f(0)>0`$ 且 $`\{t:f(t)\ge0\}`$ 是含 0 的有界闭区间。若在 $`\pm h`$ 处均严格为负，则该嵌入必有 $`|\Delta|<h`$。

## $`s\ge400`$ 的统一估计

嵌入 $`\sigma_\pm`$ 按 $`r\mapsto\pm r`$ 排列。奇数 $`s`$ 时 $`d_+=d_-=\sqrt s/2`$，偶数时 $`d_+=(1+r)\sqrt s/2`$、$`d_-=(r-1)\sqrt s/2`$。任给两个目标平移量 $`v_+,v_-`$，在 $`(v_++v_-)/2`$ 和 $`(v_+-v_-)/(2r)`$ 处分别取最近的整数 $`a,b`$，取 $`u=a+br`$ 即有 $`|u_\pm-v_\pm|\le H=(1+r)/2`$。取 $`v_\sigma=d_\sigma-B_\sigma/C_\sigma-c_\sigma(\eta)`$，得到 $`c_\sigma+B_\sigma/C_\sigma=d_\sigma+e_\sigma`$，$`|e_\sigma|\le H`$。

由 $`17/10<r<9/5`$，有 $`H<7/5`$，且
$$
 |E_\sigma|\le (D/C)_\sigma+C_\sigma(2Hd_\sigma+H^2).
$$
正嵌入有 $`D_+<100,\ C_+<11,\ (D/C)_+<A_+<14`$，代入给出 $`|E_+|<36+31d_+`$。负嵌入有 $`D_-<14,\ C_-<18/5,\ (D/C)_-<4`$，最后一式由 $`54-24r<4(7-2r)`$ 得到。故 $`|E_-|<12+11d_-`$。

当 $`s\ge400`$，有 $`d_+\ge10,\ d_->7`$，于是
$$
 f_+(\pm4)<244+124d_+-16d_+^2<0,\qquad
 f_-(\pm2)<38+22d_--4d_-^2<0 .
$$
右方两个二次式在指定范围递减，在 10 和 7 分别取 $`-116,-4`$。所以 $`|\Delta_+|<4`$ 且 $`|\Delta_-|<2`$。由于 $`4r|q|=|\Delta_+-\Delta_-|<6`$，得 $`q=0`$；进而 $`2|p|=|\Delta_-|<2`$，得 $`p=0`$。由 $`\Delta=0`$ 恢复全部 Gram 系数，若专化表示有至多五项，将违反上文线性型五平方排除。六平方恒等式给出上界，故元素 $`G(1,\theta)`$ 长度恰为六。

## 五个小参数与全局推论

Dombek 的 Proposition 3.10 覆盖 $`17\le s<15000,\ s\equiv1\bmod4`$（$`s=29`$ 有单独见证），Proposition 3.12 覆盖 $`19\le s\le511,\ s\equiv3\bmod4`$。Proposition 3.11 覆盖 $`22\le s\le506,\ s\equiv2\bmod4`$，扣除 $`\{170,178,230,238,362,442,446,454\}`$。在 $`14<s<400`$ 中仅剩下表的五个参数。[Dombek 正式全文](https://link.springer.com/article/10.1007/s10998-026-00720-1)

均取上述偶数类的 $`\eta`$，$`\theta=\eta+u`$。表中 $`(x,y)`$ 表示 $`x+yr`$。最后两列是 $`R`$ 中的行列式值，逐行以
$$
 f(t)=(A-kt)(C+t)-(B-ut)^2,\qquad k=s+(s/2)r-u^2
$$
直接计算。

| $`s`$ | $`u`$ | $`f(-2)`$ | $`f(2)`$ |
|---:|---:|---:|---:|
| 170 | $`(-12,-4)`$ | $`(-798,-434)`$ | $`(-454,-198)`$ |
| 178 | $`(11,4)`$ | $`(-808,-410)`$ | $`(-508,-254)`$ |
| 230 | $`(7,8)`$ | $`(-1240,-630)`$ | $`(-492,-242)`$ |
| 238 | $`(7,8)`$ | $`(-1112,-558)`$ | $`(-684,-346)`$ |
| 362 | $`(-17,-5)`$ | $`(-910,-390)`$ | $`(-1878,-1010)`$ |

十项均满足 $`x<0,\ x^2-3y^2>0`$，因此在两个实嵌入都严格为负。两边的 $`|\Delta_\sigma|`$ 均小于 2，仍由奇偶性推出 $`\Delta=0`$。这就补齐全部允许参数。每行两项的整数范数和区间覆盖计数可在[实算结果](../../verification/dombek-lower-branch/results.json)核对，[核验程序](../../verification/dombek-lower-branch/check.py)只用整数运算。

再用 Dombek Theorem 2.1，对于不含 $`\sqrt2,\sqrt3,\sqrt5`$ 的双二次数域，已知 $`P\ge6`$，唯一待定的是 $`K_{6,14}`$。含 $`\sqrt3`$ 的情形规范成 $`K_{3,s}`$ 后，$`s\le14`$ 中扣去含 $`\sqrt2`$ 或 $`\sqrt5`$ 的域，只剩 $`s=7,10,11,13,14`$。所以若一个全实双二次数域 $`K`$ 满足 $`P(\mathcal O_K)\le5`$，则它含 $`\sqrt2`$ 或 $`\sqrt5`$，或属于这五个域与 $`K_{6,14}`$ 组成的六域名单。这给出 Dombek Conjecture 2.3 的必要方向。反方向中，含 $`\sqrt2`$ 或 $`\sqrt5`$ 的上界已有文献；这六个域的所需上界仍需独立证明。对其余域，此处只下界到 6。[Dombek，Theorems 1.1、2.1、Conjecture 2.3 及 §4](https://link.springer.com/article/10.1007/s10998-026-00720-1)

还有一个可能给出精确值的独立问题。若 $`g_R(2)=6`$，整基降维便给出这些四次域的 $`P\le6`$。Yatsyna 2026 年 habilitation 第 11 页 §I.5 概述其与 Krásenský 的文献 [4] 时，将 $`\mathbb Q(\sqrt3)`$ 列入得到精确值的域。核对该文献原文，Theorem 1.4 明确排除这个域，紧接的段落将六列为预期值，Lemma 5.1(1) 给出的上界是七。该综述同页的 Theorem 6 给出一般上界 $`g_O(n)\le g_{\mathbb Z}(n[ K:\mathbb Q])`$。结合本项目固定型目前得到 $`6\le g_R(2)\le7`$。Dombek §4 同样把六作为进一步待证的上界。[Yatsyna，2026，第 11 页](https://www.mff.cuni.cz/data/ovzs/associate_professorship/641/thesis-habilitation-thesis-no-art.pdf#page=11) · [Krásenský–Yatsyna，2023，Theorem 1.4 与 Lemma 5.1](https://doi.org/10.1090/proc/16233) · [Dombek，§4](https://link.springer.com/article/10.1007/s10998-026-00720-1)

截至本轮检索，仅将以上结论定位为针对已公开具体问题的项目内证明草案。核查对象包括 Dombek 正式论文与按作者、整数环、六平方及含 $`\sqrt3`$ 变体检索的后续资料。检索覆盖范围有限；目前证据包括代数推导、既有项目定型引理、已发表的小参数结果与上表精确计算，独立专家评阅和全文形式化均待完成。
