# 无限实多二次域整数环中的平方长度

设 $K$ 是无限多个实二次域的合成域或其无限子域。对整数环 $\mathcal O_K$ 中可表示为平方和的元素 $S$，记 $\ell_K(S)$ 为表示它所需的最少平方项数。Daans、Gajović、Man 和 Yatsyna 提出，每个这样的 $K$ 是否都有 $\sup_S\ell_K(S)=\infty$？本方向研究素数 2 的分歧如何影响这个问题。[原论文，第 4 节](https://doi.org/10.1007/s13163-026-00562-y)

## 已证范围

| 域或见证的条件 | 项目内推导的结论 |
|---|---|
| 素数 2 的惯性群阶为 1 或 2 | 对每个这样的无限实多二次域，整数平方长度无界。二进不分歧的证明还适用于具有 Northcott 性质的无限全实域。[证明概要](research/open-directions/current-proofs.md) · [完整推导](research/open-directions/multiquadratic-shifts.md) |
| 阶四扩域在指定奇素数处满足给出的分歧条件，或嵌在一个固定有限多二次扩张和不分歧基域的合成域中 | 可从无限基域传递无界性。具体适用假设与可用的长度常数随扩域而定。[共同分歧判据](research/open-directions/mq-order-four-overlap.md) · [固定有限分歧扩张](research/open-directions/mq-fixed-ramified-block.md) |
| 用互异素数标记两侧均可数无限的完全二部图的每条边，且 $K$ 含有每个四边形四条边标号之积的平方根 | 对每个固定正整数 $L$ 和任意 $r$，可取 $K$ 的二进不分歧子域内的整平方和 $S$，使 $L^2S$ 在所有实二次域的合成域中仍需超过 $r$ 个整平方。完全图的三角形标号也给出例子。[图判据及证明](research/open-directions/mq-labelled-cliques.md) |

**任意二进惯性阶为 4 的域仍然开放。** 问题的一处困难是缩放会改变平方长度。在某些阶四域中，同一个域内既能找到四倍后仍需任意多项的见证，又能找到另一列原长度恰为 $n$、四倍后至多需七项的见证。该七项上界逐次使用固定有限全实域上的秩五二次格表示定理。[缩放后的两种见证](research/open-directions/mq-fourfold-collapse.md) · [Kala、Man、Visser 和 Yatsyna，定理 1.1](https://arxiv.org/abs/2611.21117)

## 证明与审读

- 两个不同素数乘积的平方根生成的域有显式的任意长度见证。共同平方类判据将结果推广到其他域。进一步的构造给出其每个无限子域均满足无界性的一列合成域。[素数对](research/open-directions/pair-prime-field.md) · [共同平方类](research/open-directions/common-square-class.md) · [全部无限子域的构造](research/open-directions/multiquadratic-next.md)
- 图上的支撑、奇素数处的惯性作用及符号改变下的多项式次数给出缩放后的长度下界。[三角形支撑与迹](research/open-directions/multiquadratic-frontier.md) · [路径与近极小迹](research/open-directions/graph-general.md) · [惯性与正交向量](research/open-directions/mq-fourfold-rank.md) · [次数与秩](research/open-directions/mq-boolean-rank.md) · [定量下界](research/open-directions/mq-boolean-derivative.md)
- 归档版本取自 2026 年 12 月 2 日。研究稿已接受项目内 AI 审读，所列计算使用精确整数或有理数运算；无限族结论依赖研究稿中的证明。两次验收均保留了仍需附加假设的部分。[第一轮审读](audits/open-directions/mq-order-four-overlap.md) · [第二轮逐项审读](audits/open-directions/mq-fourfold-rank.md) · [验收摘录](audits/open-directions/three-chat-round-two.md)

## 复算

从本目录使用 Python 3 运行以下命令。四个脚本均使用标准库，各自在同目录重新生成 `results.json`。

```sh
python verification/multiquadratic-length/check.py
python verification/triangle-frontier/check.py
python verification/mq-order-four-overlap/check.py
python verification/mq-fourfold-rank/check.py
```

最后一项核验包括一个有 4,096 个三角形的有限实例。其 8,192 个素数标号给出的平方长度下界为 26。[计算输出](verification/mq-fourfold-rank/results.json)
