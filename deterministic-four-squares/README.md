# 正整数的四平方构造

给定一个二进制正整数 $n$，要求输出四个整数，使其平方和为 $n$。拉格朗日四平方定理保证解总存在。本方向研究这个构造的位运算成本。对未经分解的每一个输入都具有确定性多项式时间保证的算法仍然开放。

## 主要结果

| 输入和目标 | 当前证明 |
|---|---|
| 每个 $L$ 位正整数，构造任一表示 | 可在确定性多项式位时间内生成一个 $0<d<4\sqrt{n}$ 的余数。给出 $d$ 的完整分解后，可在确定性多项式位时间内输出四个坐标。整个过程至多需要一次分解，所查询整数的位长至多为 $\lceil L/2\rceil+2$。辅助素数的上界使用 Bach–Sorenson 定理和 Dirichlet GRH 的外部核验。随附实现采用试除，分解成本须另计。[证明](research/open-directions/four-square-halfsize-factor.md) · [文献依据与成本复核](audits/open-directions/four-square-halfsize-factor.md) |
| 奇输入，构造含一对相邻坐标的表示 | 对每个固定的 $B>0$，可选择多项式位预算，使充分大的 $(X,2X]$ 中至多有 $O_B(X/(\log X)^B)$ 个奇输入未取得表示。这条覆盖定理不依赖 GRH。[近平方扫描的证明](research/open-directions/four-square-near-square.md) · [稀疏平方移位的另一证明](research/open-directions/four-square-sparse-shifts.md) |
| 每个正整数，随机抽取一个表示 | 对所有有序、带符号、允许零的整数四元组，可以严格等概率抽样，期望位成本是输入位长的多项式。[格与 Hurwitz 整环的构造](research/open-directions/four-squares.md) · [有限核验](verification/four-square-lattices/results.json) |

寻找任一表示还有两种等价表述：在奇模数上寻找圆锥点，以及对三平方子问题寻找可由两条整除式核验的短证书。已知证书可以确定性地解出坐标；一般输入上如何快速产生证书仍待解决。[圆锥归约](research/open-directions/deterministic-next.md) · [Gram 证书的双向构造](research/open-directions/four-square-gram-certificate.md) · [固定坐标表的限制](research/open-directions/four-square-conic-fixed-coordinates.md)

## 运行示例

在本目录中运行以下命令。程序使用 Python 标准库，发布副本在 Python 3.14 上经过核验。Windows 可用 `py -3` 替换 `python`。

```bash
python verification/four-square-halfsize-factor/check.py --n 231 --certificate
python verification/four-square-deterministic-coverage/search.py 1177 --near-only
python verification/four-square-lattices/sample.py 9
```

第一条返回 $231=15^2+2^2+(-1)^2+1^2$，并输出余数 $d=6$ 的分解和格证书。第二条在偏移 18 处找到 $1177=2^2+1^2+34^2+(-4)^2$。第三条在 9 的所有有序带符号表示中随机返回一项。

## 复核与其他证明

从源码重新生成半位长归约、三元格证书和固定坐标障碍的三份 JSON，可运行以下命令。第一套验证覆盖 $1$ 至 $10{,}000$ 的全部正整数，第二套对 2,196 个带符号非零三元组进行了证书往返核验。密度与渐近运行时间的论证见相应证明稿。

```bash
python verification/four-square-halfsize-factor/check.py
python verification/four-square-gram-certificate/check.py
python verification/four-square-halfsize-factor/conic_obstruction.py
```

- 其他确定性归约和可证明的输入子族包括[多项式特化](research/open-directions/four-square-construct.md)、[指数条件的密度](research/open-directions/four-square-frontier.md)及[混合指数算法](research/open-directions/four-square-signed-exponents.md)。
- 关于二平方乘子，已有[有理下降、固定和可变乘子归约](research/open-directions/four-square-uniform.md)及[逐输入计数和短表存在性](research/open-directions/four-square-many-multipliers.md)。全体输入上的短表生成和坐标构造仍开放。
- 各项的文献归属、项目内部 AI 审读和有限计算分别见[历次复核摘录](audits/open-directions/four-square-reviews.md)、[相邻坐标与乘子](audits/open-directions/four-square-deterministic-coverage.md)及[分解归约与证书](audits/open-directions/four-square-halfsize-factor.md)。本项目新增结果尚未经外部同行评审或完整形式化验证。
