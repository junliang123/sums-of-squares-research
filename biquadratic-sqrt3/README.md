# 全实双二次数域整数环中的平方和

对全实双二次数域 $K$，令 $P(\mathcal O_K)$ 为其整数环中每个可表示的平方和所需最少平方项数的上确界。本目录研究哪些域满足 $P(\mathcal O_K)\le 5$，以及含 $\sqrt3$ 的域族最终取值为 6 还是 7。证明稿使用中文，早期六平方下界另有英文 LaTeX 稿。

## 五平方分类

项目中的分类证明给出 $P(\mathcal O_K)\le 5$ 的充要条件。$K$ 包含 $\sqrt2$ 或 $\sqrt5$；或者 $K=\mathbb Q(\sqrt3,\sqrt s)$，其中 $s\in\{7,10,11,13,14\}$；或者 $K=\mathbb Q(\sqrt6,\sqrt{14})$。对 $K(3,10),K(3,11),K(3,13),K(3,14),K(6,14)$，现有上下界给出精确值 5。$K(3,7)$ 的四项上界仍开放。六平方候选与小参数结果的归属、已知的五项见证，以及各个新增上界的依赖见下列材料。[分类证明](research/open-directions/five-square-classification.md) · [四个域的复核和有限证书](audits/open-directions/k313-classification.md) · [六平方下界与 Dombek 的原问题](research/open-directions/dombek.md)

## 根号三族的最终值

令 $R=\mathbb Z[\sqrt3]$，令 $g_R(2)$ 为可表示的二元型所需最少线性型平方项数的上确界。对于无平方因子且 $3\nmid s$ 的整数 $s\ge 4\,631\,891\,364$，已得
$$P(\mathcal O_{\mathbb Q(\sqrt3,\sqrt s)})=g_R(2)\in\{6,7\}.$$

若有需要七项的可表示正定二元型，其非零表示值的最小范数 $\mu$ 与 Gram 行列式 $D$ 必须满足
$$1200<\mu<129600,\qquad \mu^2/16\le N(D)<8100\mu.$$
剩余范围有显式整系数界和逐型判定程序，尚未穷尽。找到一个确需七项的可表示型将确定最终值为 7；排除全部这样的型将确定为 6。[稳定性与判定范围](research/open-directions/binary-six-explicit-window.md) · [逐型判定程序](verification/binary-six-window/decide.py) · [本轮审读与计算范围](audits/open-directions/binary-six-final-round.md)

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

材料取自 2026 年 12 月 2 日的研究检查点 `a0670c057bd9`。历史稿中的范围反映写作时的结果；现状见上面的分类定理和显式有限范围。两份早期 JSON 的本机路径已改为可移植名称。
