# 全实双二次数域整数环中的平方和

对全实双二次数域 $K$，令 $P(\mathcal O_K)$ 为其整数环中每个平方和所需最少项数的上确界。本目录包含含 $\sqrt3$ 的域族的精确值定理，以及较早的五平方分类。[精确值论文 PDF](papers/sqrt3-exact-six/sqrt3-exact-six.pdf) · [LaTeX 源码与复算说明](papers/sqrt3-exact-six/) · [中文完整证明](research/open-directions/binary-third-exact-six.md)

## 五平方分类

项目中的分类证明给出 $P(\mathcal O_K)\le 5$ 的充要条件。$K$ 包含 $\sqrt2$ 或 $\sqrt5$；或者 $K=\mathbb Q(\sqrt3,\sqrt s)$，其中 $s\in\{7,10,11,13,14\}$；或者 $K=\mathbb Q(\sqrt6,\sqrt{14})$。对 $K(3,10),K(3,11),K(3,13),K(3,14),K(6,14)$，现有上下界给出精确值 5。$K(3,7)$ 的四项上界仍开放。六平方候选与小参数结果的归属、已知的五项见证，以及各个新增上界的依赖见下列材料。[分类证明](research/open-directions/five-square-classification.md) · [四个域的复核和有限证书](audits/open-directions/k313-classification.md) · [六平方下界与 Dombek 的原问题](research/open-directions/dombek.md)

## 根号三族的最终值

令 $R=\mathbb Z[\sqrt3]$。每个可写为整线性型平方和的二元型都至多需要六项，且有固定型恰需六项。对所有平方自由、$3\nmid s$ 的整数 $s>14$，有

$$P(\mathcal O_{\mathbb Q(\sqrt3,\sqrt s)})=g_R(2)=6.$$

证明先约化两个无界范围，再对 24,652 个首项的 788,864 个余类给出局部门槛。门槛以下的 1,590,217 个候选由 1,230,509 条证书覆盖。独立程序按相反顺序计数并核对证书。数域下界同时使用专化证明、Dombek 已发表的有限参数结果以及五个补充参数的显式证书。[审读与完整复算命令](audits/open-directions/binary-third-round.md) · [门槛表](verification/binary-third-local/head-cutoffs-refined.txt) · [射线证书](verification/binary-third-cover/witnesses.bin.gz)

## 证明与证据

| 主题 | 材料 |
|---|---|
| 早期固定二元型、六平方下界、整基与范数论证 | [中文整合证明](research/v3-synthesis/proof.md) · [Junliang Li、Chengwei Cui 的英文稿](papers/biquadratic-sums-of-squares/v2-authored/main.tex) |
| 从固定型专化到数域整数环 | [最终值专化](research/open-directions/eventual-value.md) |
| 大行列式、局部提升与例外搜索 | [局部条件与界](research/open-directions/binary-six-lifts.md) · [候选与整格嵌入](research/open-directions/binary-seven-search.md) |
| 分类的有限部分与根号三判定 | [四域集成证书](verification/k313-classification/release-results.json) · [根号三集成证书](verification/binary-six-window/release-results.json) |
| Lean 局部引理 | [仅依赖标准库的局部引理](formalization/Pilot.lean) |

各稿列明引用的文献、项目内数学审读、有限核验分别覆盖的命题。分类与最终值范围已做项目内部审读；整个新证明的外部同行评审与完整形式化仍待完成。

## 运行

在本目录下使用 Python 3。前两个命令读取提交中的有限证书，重新生成相应核验输出。重新做特殊首项的 864,780 项枚举还需要支持 C++17 的 `g++`。部分其他格邻接与压缩脚本使用 NumPy 或 OpenMP。

```sh
python -B verification/binary-six-window/release.py
python -B verification/k313-classification/check_release.py
python -B verification/binary-seven-search/head28.py
```

早期资料取自 2026 年 12 月 2 日的数学检查点，论文和证书来自 12 月 3 日的验收版本。[固定的论文与证书归档](https://github.com/junliang123/sums-of-squares-research/tree/sqrt3-exact-six-v1/biquadratic-sqrt3)保留该次发布的文件。
