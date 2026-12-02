# 根号十三域与根号三族的核验记录

本方向在独立工作树从 `v0.10.1-current-proofs`（`52050ab`，数学版本 `7d14267`）继续。先分别检查整基、二进剩余条件、单位平方约化后的谱阈值与有限段的覆盖量词，再判断能否合为全局上界。根号三子域的二元型不变量单独登记。

## 分类与证书复核

四域完整结论与归属见[分类定理](../../research/open-directions/five-square-classification.md)。起点 `52050ab` 包含旧三方向总稿，专用审查起点为 `8d3ac71`。谱定理只用于全正、平方模二的奇范数目标；每个域分别验证唯一二进素位、减去单位平方后的迹损失、余项范数下界以及有限区间端点。根号十三域另用 36 种 $`2,3`$ 剩余模式和单素矩完成同一拼接。

**谱证书。** 根号十三域逐个覆盖 98 个小奇素位，复合矩表按全部约化生成元取上包络。根号十及根号十四域保留 $`Z_d^{-1}`$，其对角项精确等于 $`d^{-1}`$ 中四平方和为 1 的有序计数除以 8。独立审读检查了左、右端点及水平 $`H`$ 的定向条件，恢复了两张数表中的全部 373、564 种赋值组合，并在 17 个分式理想例上用有理素数公分母重数。根号六、十四域单独验证小素理想生成元，上方 112 个素位共 32 种范数；用到另一二次子域的相对范数和有重数的直接卷积复核了全部 69 个有序计数（含各范数的零次幂），无差异。高于截断点的未知素位用全称不等式 $`L/4^{\Omega}`$ 与逐节点的范数界处理。[主素与复合矩](../../research/open-directions/k313-spectrum.md) · [分式理想归一化](../../research/open-directions/k310-k314-spectrum.md) · [373、564 种赋值组合与 17 项独立计数](../../verification/k313-classification/fractional-results.json) · [根号六、十四域全部矩的复算](../../verification/k614-classification/moment-crosscheck.json)

**有限压缩。** 根号三的三个域使用两个四次域平方加至多三个子域平方。在根号六、十四域，只把真正枚举到的子域三平方收入表，主程序逐个访问高度。独立审查还在高度 160 将 52 个单平方的三重和直接与该表逐点比较，得到相同的 1,297 个三平方值。四域均将剩余目标的五个整根存档，检查根整性和逐项恒等式。明确的根以及复跑程序分别见[根号十域](../../verification/k310-compression/results.json)、[根号十三域](../../verification/k313-compression/results.json)、[根号十四域](../../verification/k314-compression/results.json)、[根号六、十四域](../../verification/k614-classification/finite-results.json)。

**独立的完整范围检查。** 主枚举按 $`(b,c,d)`$ 分列，以 $`a`$ 的单调性求范数端点。另一套程序固定 $`(a,b,c)`$，沿 $`d`$ 切单位半空间，改在另一二次子域取相对范数。在全正线段上，各嵌入的对数之和凹，范数严格超界者形成一个区间，故可从两端分别枚举界内点。带入整基同余和全高度预算后，四个域的每一层所得 $`(\#,\sum b,\sum c,\sum d)`$ 均与主枚举的摘要相同。两种方法的完整性分别来自各自的界与遍历；摘要只作交叉证据。实际数目从 $`K(3,10),K(3,13),K(3,14),K(6,14)`$ 依次为 52,443,375、11,252,020、101,812,750、28,859,431。四个文献下界见证均已另用整平方穷举核验。[10 的复算](../../verification/k313-classification/k310-census.json) · [13 的复算](../../verification/k313-classification/census-results.json) · [14 的复算](../../verification/k313-classification/k314-census.json) · [6、14 的复算](../../verification/k313-classification/k614-census.json) · [下界复算](../../verification/k313-classification/witness-results.json) · [根号十三域下界与局部修正](../../verification/k313-classification/local-results.json)

## 二元型

已逐段复核三平方余项以及通过 Chan–Kim–Raghavan 单类三元格得到的 $`\langle1,1,2\rangle`$ 余项，取整误差分别给出 $`194`$ 与 $`437`$ 的阈值。两条证明都保留首列的理想或同余假设。前两种结构留下的 108 个余类涵盖在同一首系数下，第三种正交子格以及其有限补段的 3,474 个候选均已逐项处理。另一程序独立生成 40 个切片、18,091 个候选，核对二进 Hensel 初值。由此来证明 $`\mu(F)\le500`$ 的全部可表示正定二元型至多六项。这一端点约束范数极小值，对行列式无大小要求。[完整推导及局部限制](../../research/open-directions/k313-binary.md) · [主计算](../../verification/k313-binary/results.json) · [切片交叉核验](../../verification/k313-binary/crosscheck-results.json)

另核对 ELMW 定理 2.1 的余维条件、引理 2.6 的局部原始性，以及式 (2.19) 对带水平测试函数的适用性。对秩五补格，标记模数取首项范数 $`N(A)`$，保留首列后得到的是行列式的统一多项式充分界。剩余范围为 $`500<\mu\le M`$、$`N(D)\le c_1\mu^{c_2}`$；给定首项、行列式和内积剩余类后可恢复整系数。数值上限和剩余型的完整表示证书仍待取得。[两种统一界与完整标记论证](../../research/open-directions/binary-effective-level.md) · [ELMW 第 2 节](https://arxiv.org/pdf/2503.21068#page=8)

四域各阈值间的有理不等式、证书中的计数与逐高度摘要，以及各目录的程序、输入和结果哈希，一并见[集成核验](../../verification/k313-classification/release-results.json)。

项目内 AI 数学审读、引用的文献定理、Dombek 已发表的小迹计算以及本轮逐域实际计算的证据分别保存。未取得外部同行评审或完整形式化认证。
