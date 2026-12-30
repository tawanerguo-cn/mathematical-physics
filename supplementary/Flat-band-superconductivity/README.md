# 补充材料　二维平带超导体的多体激发和穿磁通代价

相关论文见[第 03 篇](../../preprints/03-Projected-flat-band-superconductivity/README.zh-CN.md)。本页保留初版的推导记录。按旧文节号或式号引用的链接可结合[版本对照](../../history.zh-CN.md)查阅。

研究 [Gao、Han、Khalaf 附录 B 式 (B1)–(B3)](https://arxiv.org/pdf/2506.18969#page=10) 的两个模型。模型 I 是拓扑棋盘格下带投影，模型 II 是可调量子几何的平带，表中取 $\xi=1$。只保留下带投影的相互作用，舍去带内色散。每个自旋有 $M=L^2$ 个态，各放 $k$ 个电子，$1\le k<M$，取 $g=|U|$。所有结论均为零温结果。

## 一对电子的能量，为什么能决定任意填充的最低激发？

**对充分大的每个有限 $L$，整个多体第一正能量与单对第一正能量精确相等，重数均为四。** 尺寸阈值对所有内部填充一致，尚未算出具体数值。只固定总电子数 $2k$ 也成立。定理使用有限环面，能隙随边长增长而趋于零。

| 模型 | 多体隙 $\Delta_k/g$ 在大 $L$ 时的展开，余项 $O(L^{-6})$ |
|---|---|
| I | $1.693723428884\ldots L^{-2}-4.736683719207\ldots L^{-4}$ |
| II，$\xi=1$ | $\pi^2/(4L^2)-7\pi^4/(48L^4)$ |

表中小数代表精确系数的近似值，见[单对色散与常数](../../preprints/03-Projected-flat-band-superconductivity/paper.zh-CN.md#sec-4)。此外，将能量乘上 $L^2/g$ 后，任意固定有界窗口的完整多体谱都收敛到按玻色多重集计数的二次色散之和，允许的非零动量个数不超过 $\min(k,M-k)$。

1. [全谱与有限磁通](../../preprints/03-Projected-flat-band-superconductivity/paper.zh-CN.md#sec-3)先将投影密度的平方和与全部单粒子轨道之间的跃迁平方和比较。由此得到全空间的下界，赝自旋比最大值少 $r$ 时至少需要 $cgr/L^2$ 的能量。
2. [单对等隙与多对低能谱](../../preprints/03-Projected-flat-band-superconductivity/paper.zh-CN.md#sec-5)再排除更低的多对激发。关键是证明低能波函数不能集中在粒子相互靠近的区域。[另一份紧性证明](复核/低能紧性.md)还给出截断频率和逼近误差的定量关系。

## 穿入有限磁通的能量

对两个自旋施加同一电子扭角 $\theta$，记 $\nu=k/M$。按原文 (B3) 的投影密度差平方定义哈密顿量，则
$$
 E_k(\theta)\asymp g\nu(1-\nu)\operatorname{dist}(\theta,\pi\mathbb Z)^2 .
$$
上下界对所有扭角同时成立。模型 I 可取 $L\ge2$，模型 II 在 $\xi=1$ 时可取 $L\ge3$。见[主证明第 7–9 节](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/006-Flat-band-superconductivity/%E5%85%A8%E8%B0%B1%E4%B8%8E%E6%9C%89%E9%99%90%E7%A3%81%E9%80%9A.md)和[独立绕环比较](复核/绕环比较.md)。这比只知零扭角处的二阶导数多控制了有限角度下多体态重新优化后的能量。零能点相隔 $\pi$ 并不意味着整条能量曲线严格有 $\pi$ 周期。

两个例外都可解析验证。模型 II 的 $L=2$ 在任何扭角都保持零能。模型 I 在奇数 $L$ 时，直接投影的吸引四费米项与原文的平方项相差轨道势，前者在 $\theta=\pi$ 的基态能量反而低于零场。详见[带投影、重叠图与两种哈密顿量的区别](../../preprints/03-Projected-flat-band-superconductivity/paper.zh-CN.md#sec-2)。偶数 $L$ 的模型 I 和所有尺寸的模型 II 在固定粒子数下只有常数平移。

## 哪些结果已有先例，如何复算

- [第一阶段选题](选题.md)与[文献核对](文献核对.md)说明精确配对态、单对分支和无穷小刚度的已有证明。全周期界不涉及非零温度，也不将投影近似自动推广到有带间散射的体系。
- [第二阶段选题](低能谱选题.md)与[查新](低能谱查新.md)区分单对计算、海森堡铁磁体的渐近排序和本题的全费米子低能谱。在所核对的材料中未找到覆盖这些加强结论的先前证明。
- [小环面全谱与扭角](checks/README.md)、[单对色散](checks/dispersion/verify.py)及[两对近似本征态](checks/multimode/README.md)给出脚本和数据。数值核对不能给出等隙定理中的统一尺寸阈值。
