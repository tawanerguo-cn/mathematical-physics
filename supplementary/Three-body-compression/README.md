# 补充材料　费米 Moore–Read 模型的压缩能

相关论文见[第 11 篇](../../preprints/11-Gaps-and-compression/README.zh-CN.md)。本页保留初版的推导记录。按旧文节号或式号引用的链接可结合[版本对照](../../history.zh-CN.md)查阅。

[主定理与简短证明](../../preprints/11-Gaps-and-compression/paper.zh-CN.md#sec-3)　·　[选题](选题.md)　·　[已有结论及区别](文献核对.md)

在均匀场球面、两个周期都变大的环面和一般局部趋平闭曲面上，记 $N_*$ 为最后一个有零模的电子数，$k=(N-N_*)_+$。对三电子接触和投影之和，在充分大时，
$$
 8\times10^{-12}\, k\ \le E_0(N)\le(6+o(1))\,k.
$$
从只多一人到满占据，允许任意扭转。左边的数是保守的显式下界，未量化开始适用的尺寸。右边的 $6$ 由满占据固定。还有一个非零宽度的化学势区间，整个区间内基态粒子数为 $N_*$，且上方有一致正隙。缓变正磁场的因子见主文。

[Liang 与 Yao 的问题 2](https://arxiv.org/pdf/2612.12659#page=40)询问稀疏过填的代价。这里解决费米三体均匀场情形，包括按磁平移不变态的平均填充定义的无限平面变分问题。证明从[曲面正隙定理](../../preprints/11-Gaps-and-compression/paper.zh-CN.md#sec-2)保留的六体远项出发，采用 [OpenAI 球面两体工作](https://github.com/openai/math/blob/main/preprints/Uniform-Stability-of-the-Spherical-Laughlin-Gap-October-5-2026/build/sections/07-energy.tex)的局部粒子损失思路。

| 要核对的结论 | 推导 |
|---|---|
| 球面的奇偶修正、正亏格上的最大零能粒子数、有限尺寸的逐人上界 | [零模数阈值和上界](复核/最大零能粒子数与逐人上界.md) |
| 六体远项为什么足以按实际距离截断，并保持系数一 | [从双标记到真实距离](复核/从双标记到真实距离.md) |
| 怎样让移除后保留的能量降低，而且每次最多移除固定人数 | [主文第 3、4 节](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/015-Three-body-compression/%E8%B4%B9%E7%B1%B3%E4%B8%89%E4%BD%93%E6%A8%A1%E5%9E%8B%E8%BF%87%E5%A1%AB%E5%90%8E%E7%9A%84%E8%83%BD%E9%87%8F.md) |
| 怎样给出一个具体斜率 | [全纯性与分部积分](复核/分部积分的显式下界.md) |
| 无限平面变分能量在半满处右导数存在，且落在 $[8\times10^{-12},9/2]$ | [方环面与平面间的双向构造](复核/从方环面到无限平面.md) |
| 对任意有限周长有界区域，超出半满的电子数受区内接触能与周长控制 | [拼接两个量子态](复核/任意区域内的电子数.md) |
