# 根号三族最终值的一轮攻关与审读

基线为统一验收 `de85f05`，本方向预备检查点为 `0b6d8dc`。本轮只考察 $`R=\mathbb Z[\sqrt3]`$ 的二元型长度。记 $`D`$ 为 Gram 行列式，$`\mu`$ 为正定型在非零整向量上的范数极小值。充分大的规范根号三族的最终值等于 $`g_R(2)`$。六项下界由前稿的固定型给出，七项上界采用 Krásenský、Yatsyna。现有证明仍允许 6 和 7 两个数值。[最终稳定性及下界出处](../../research/open-directions/eventual-value.md)

## 实际闭合的两个范围

一、所有可表示正定二元型在 $`\mu\le1200`$ 时至多六项，行列式没有上限。范数 500 以内沿用已验收证明。在 $`500<N(A)\le1200`$ 中，有理平衡首项不超过 34，沿用有理首项定理。非有理平衡首项的两整数参数 $`(a,b)`$ 满足 $`b>0`$ 为偶数、$`2b\le a`$、$`N(A)=a^2-3b^2`$。全部 130 个首项经原程序的首列穷举、内积剩余类和有限补段重新核验，必要内积余类合计 **110,831**，其中 **110,493** 类由原有首列模型覆盖。独立程序确认全部余下 338 类只出现在 $`A=28+6\sqrt3`$。

对此首项，分式 Schur 补给 $`S=\sqrt{N(D)/676}\ge58`$ 的六项定理。在 $`S<58`$ 的 676 个内积类上重建全部 41,326 个非空整数区间，共 864,780 个候选，其中 860,744 个有满秩六项提升，3,983 个有秩至多三的提升，余下 53 个连半正定整提升都不存在。主程序的逐项目标、矩阵与拒绝证书由独立入口复算，输出摘要一致。这些结论适用于固定首项下的全部可表示型；取该首项是否为范数极小值不影响此步。[首项及小行列式证明](../../research/open-directions/binary-seven-search.md) · [各首项及有限补段记录](../../verification/binary-six-window/head-results.json) · [独立首列检查](../../verification/binary-seven-search/primitive-heads-results.json) · [特殊首项复算](../../verification/binary-seven-search/head28-results.json)

二、若 $`\mu>500`$ 且 $`N(D)\ge8100\mu`$，每个两实处正定且对角元模二为平方的二元型都可嵌入 $`I_6`$。在四元整 Gram 提升中，二进种子、奇素数处的秩条件和两个实嵌入的 Schur 补同时满足。原先幂次界中的隐常数在这里不再需要。粗界覆盖 $`S\ge356`$，含 $`S\ge2^{32}`$ 的解析尾。精化部分覆盖 $`90\le S<356`$ 的 231,952 个矩形，其中 8,312 个使用实际首项，16,208,444 次首项及余类组合检查均通过。另有七个模八模板给出与此筛法独立的较粗极小值上界。[统一实窗口](../../research/open-directions/binary-six-explicit-window.md) · [局部判定与精化证明](../../research/open-directions/binary-six-lifts.md) · [精化证书](../../verification/binary-six-lifts/window.json) · [模八模板](../../verification/binary-seven-search/template-results.json)

## 七项见证的搜索及其他全称结果

从 6,144 个确有局部有理嵌入障碍的四元提升出发，得到的可表示二元型均有 $`\mu\ge1296`$。逐型改变提升，在四参数坐标改变量至多一内都找到了可嵌入六平方的另一个提升；原障碍素数分布为 2 处 3,072 项，3、5、7 处各 1,024 项。在另一个有声明系数界的测试盒中，全部 47,192 个满足两实处特征值条件的型也有六项提升。指定内积及首项的另一个完整切片亦已复算。这些计算均保留其量词。[定向搜索](../../verification/binary-seven-search/results.json) · [系数盒检查](../../verification/binary-seven-search/interval-results.json) · [单切片核验](../../verification/binary-six-window/slice-results.json)

另证所有局部可用正定 $`F`$ 的 $`2F,3F`$ 至多六项，$`(4+2\sqrt3)F,4F,9F`$ 至多五项。依据为五维标准格的属内六个整类、240 条三进近邻和采用的 90 条二进近邻；指定的 13/64 个二进组合在 $`\mu\ge1513`$ 时还给出未缩放的六项结论。外部输入为属内原始表示定理与 Mimura 的连通性引理。小乘子无法在所有型上直接取消，分稿给出实际模类覆盖与剩余。[五维属及剥离证明](../../research/open-directions/binary-six-genus.md) · [整矩阵与结果](../../verification/binary-six-genus/main-results.json)

## 未决的精确引理

每个可表示秩一型已由既有结论压到三项。因 Hermite–Humbert 常数为 4，七项正定型若存在，必满足
$$
1200<\mu<129\,600,\qquad \mu^2/16\le N(D)<8100\mu<1\,049\,760\,000 .
$$
给定极小首项并平衡单位、中心化内积，写 $`A=a+2h\sqrt3,\ C=c+2e\sqrt3`$，可取 $`a<720,\ c<1890`$，其余四个有理整数系数也有显式闭界。要得到 6，尚需证明此范围内每个有半正定整提升的型都至少有一个能嵌入 $`I_6`$ 的提升。要得到 7，给出此范围中的一个可表示型，并排尽该型的全部六项提升即可。本轮完成了每型的有限充要判据和区间上方的全称证明，尚未穷尽这个剩余系数盒。[有限范围及系数界](../../research/open-directions/binary-six-explicit-window.md) · [逐型或逐切片的确切判定](../../verification/binary-six-window/decide.py)

**对原数域族的推论。** 对所有规范 $`s\ge324\cdot3781^2=4\,631\,891\,364`$，均有 $`P(\mathcal O_{\mathbb Q(\sqrt3,\sqrt s)})=g_R(2)`$。六项情形用已有 $`s>14`$ 下界；七项情形中把七项见证移入已证系数盒，再用 $`M<3780`$ 的固定型专化。这个显式起点独立于剩余判定的答案。[推导与文献依赖](../../research/open-directions/binary-six-explicit-window.md)

## 复跑

在仓库根目录，以下入口分别复现首项覆盖、特殊首项全部次项、局部种子与实窗口。首项脚本默认从源重新计算。

```powershell
py -3 verification/binary-six-window/heads.py --limit 1200 --jobs 5
py -3 verification/binary-seven-search/head28.py
py -3 verification/binary-six-lifts/check.py --output verification/binary-six-lifts/results.json
py -3 verification/binary-six-window/check.py
py -3 verification/binary-six-lifts/window.py
py -3 verification/binary-six-window/slice_check.py
py -3 verification/binary-six-window/release.py
```

集成检查核对实际首项集合、遗漏类的逐项摘要、数值端点及文件哈希。完整数学论证依赖上述各分稿，同行评审与完整形式化尚待完成。[集成核验记录](../../verification/binary-six-window/release-results.json)
