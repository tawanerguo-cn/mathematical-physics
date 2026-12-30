# 补充材料　多体接触模型的体压缩能

相关论文见[第 11 篇](../../preprints/11-Gaps-and-compression/README.zh-CN.md)。本页保留初版的推导记录。按旧文节号或式号引用的链接可结合[版本对照](../../history.zh-CN.md)查阅。

[主定理与证明](../../preprints/11-Gaps-and-compression/paper.zh-CN.md#sec-4)　·　[选题](选题.md)　·　[与已有工作的关系](文献核对.md)

对单组分的 Laughlin 和 Read–Rezayi 模型，取交换符号 $(-1)^M$，粒子对有 $M$ 阶零点，去掉这些零点后禁止 $k+1$ 人重合。对相应的局部正接触能，任给 $\epsilon>0$，在充分大的二维环面及磁长尺度局部趋平的闭曲面上，
$$
 N\le\left(\frac{k}{kM+2}+\epsilon\right)L+C_\epsilon\langle H\rangle .
$$
允许所有粒子数、边界扭角和有固定正上下界的可测单粒子权重。费米、玻色两种统计都适用。零能态在任何半径趋于无穷的物理球内，平均粒子数与球内磁通之比也至多为 $k/(kM+2)+o(1)$。

这给出 [Liang 与 Yao 第 40 页问题 1](https://arxiv.org/pdf/2612.12659#page=40)所问的大环面与多通道结果。要求超过临界值一个固定正数，由此得到每个磁通量子的能量为正。它不直接给出中性激发隙或稀疏过填时的斜率。[费米三体模型](../Three-body-compression/README.md)在更窄范围已有线性下界。

- [主文第 2 至 4 节](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/016-Contact-interaction-compression/%E5%A4%A7%E7%8E%AF%E9%9D%A2%E4%B8%8E%E9%97%AD%E6%9B%B2%E9%9D%A2%E4%B8%8A%E7%9A%84%E5%A4%9A%E4%BD%93%E5%8E%8B%E7%BC%A9%E8%83%BD.md)给出次数限制、由受罚行生成低次单项式的证明，以及玻色高占据的矩估计。
- [加权圆盘投影的平均](复核/加权圆盘投影的平均.md)在算符范数下控制权重改变时的误差，按窗口半径的倒数趋零。
- [赝势通道与局部全纯行](复核/赝势通道与局部全纯行.md)核对周期化、傅里叶表示和固定体数投影之和。
- [单一成团通道](复核/单一成团通道.md)证明除两体项外，仅惩罚成团顶次的一个适当方向也够用。
