# 补充材料　形变 Motzkin 链的全谱隙和零磁化激发态

相关论文见[第 01 篇](../../preprints/01-Path-chain-spectra/README.zh-CN.md)。本页保留初版的推导记录。按旧文节号或式号引用的链接可结合[版本对照](../../history.zh-CN.md)查阅。

对 [Zhang、Ahmadain 与 Klich](https://arxiv.org/pdf/1606.07795#page=6) 的最近邻模型，振幅权重为 $t^A$。这里 $N$ 表示总格点数，$t>1$ 与颜色数 $s\ge1$ 固定。原文按偶数长陈述，本项目也证明了同一组局域项在奇数链长的结论。

**全谱。** 第一正能量满足
$$
-\log_t\Delta_N=N^2/4+N+O_{s,t}(1).
$$
[主证明式 (2)、(5)](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/002-Motzkin-chain/%E5%85%A8%E8%B0%B1%E9%9A%99%E4%B8%8E%E5%A5%87%E5%81%B6%E7%B3%BB%E6%95%B0.md) 给出相对误差趋零的渐近式。领先系数有最小周期 4。单位边界罚和将哈密顿量压缩到两个端点罚项公共核上的硬边界具有同一首项。对充分大的 $N$，两种模型的第一正能级均恰有 $2s$ 重，每个态恰有一个未配对步。

**每种颜色磁化分别为零。** 这里的最低激发与全谱最低激发不同。记 $q=t^{-2}$，$\rho_l=q^{l^2/8+l/2+1/4}$，令 $K_l$ 为主证明式 (5) 的系数。对 $s\ge2$、单位端点罚，零磁化扇区隙为 $(2K_{N-1}+o(1))\rho_{N-1}$，重数为 $s-1$。最低态近似为首尾一对同色自旋和中间 $N-2$ 格基态的乘积，首尾各颜色系数之和为零，向量范数误差随长度指数衰减。

在双色链上，首尾颜色叠加为 $(|u^1 d^1\rangle-|u^2 d^2\rangle)/\sqrt2$。因此第一中性激发态和基态的半链纠缠熵之差趋于零。更一般的颜色系数如何改变熵的常数项，见[零磁化证明式 (2)、(3)、(10)](https://github.com/tawanerguo-cn/mathematical-physics/blob/991d9aa51943fce475306398b83fc4df91a24272/preprints/002-Motzkin-chain/%E9%9B%B6%E7%A3%81%E5%8C%96%E6%BF%80%E5%8F%91%E6%80%81%E4%B8%8E%E7%BA%A0%E7%BC%A0.md)。

[Logarić 等图 2 和式 (20)](https://arxiv.org/html/2610.32037v1#S2.SS3) 考察了这个中性态的体积律纠缠与在另一哈密顿量下的稳定性。对几乎处处的固定零对角厄米局域矩阵，本项目得到形变后能量方差与原中性隙同阶。它给出保真度损失时间的下界，不确定实际长时间衰减曲线。

## 证明与核验

| 入口 | 作用 |
|---|---|
| [选题](选题.md) · [零磁化补题](零磁化补题.md) | 固定模型、物理问题和验收条件 |
| [全谱隙与奇偶系数](../../preprints/01-Path-chain-spectra/paper.zh-CN.md#sec-4) | 形状权重、全空间分解、精确上下界、硬边界与第一重数 |
| [零磁化激发态与纠缠](../../preprints/01-Path-chain-spectra/paper.zh-CN.md#sec-5) | 中性隙、首尾结构、熵和方差的双边界 |
| [单下降步的独立推导](复核/单下降步.md) | 用整数面积损失给出同一领先系数，将取整因子吸收到系数里 |
| [扇区下界](复核/扇区下界.md) | 独立推导，并分辨第二组能级和余谱尺度。此文 $\lambda_r$ 的下标是除去分隔步后的普通长度，等于主证明的 $\lambda_{r+1}(1)$ |
| [方差核对](复核/方差核对.md) | 对一般局域矩阵的方差下界与例外 |
| [全空间整数核验](checks/full_spectrum/README.md) | 96 个小矩阵，单位罚和硬边界，包含两格链的额外简并 |
| [零磁化数值核验](checks/neutral/README.md) | 16 组浮点计算，报告熵、重叠和方差，形变使用独立随机矩阵 |
| [系数脚本](checks/constants.py) · [数据](checks/coefficients.csv) | 用无穷乘积与有限半链递推交叉核对 32 组系数和熵的常数项，同时比较两份证明的规范 |
| [文献核对](文献核对.md) | 原文定理、半链长换算、既有试探函数可给的界和检索范围 |

在本目录运行以下命令只读核验结果。数值计算均不参与渐近定理证明。

~~~powershell
python -X utf8 -B checks/constants.py
python -X utf8 -B checks/full_spectrum/check.py
python -X utf8 -B checks/neutral/check.py
~~~

## 最接近的既有工作

[Levine 与 Movassagh 的定理 1](https://arxiv.org/pdf/1611.03147#page=13) 对多色链给出平方指数上界。原文的 $n$ 是半长，换成总长 $N$ 后为 $4Ns\,t^{-N^2/12}$。[Logarić 等式 (19)](https://arxiv.org/html/2610.32037v1#S2.E19) 把总长代入了半长的位置，给出的更强界无法从所引定理推出，按该文式 (13)–(18) 的总长定义也与本项目的下界不相容。[Andrei、Lemm 与 Movassagh 的定理 1.3](https://arxiv.org/pdf/2204.04517#page=5) 则已给出单色链及硬边界的普通指数上界。

截至 2026 年 12 月 29 日的检索，未见同一全谱渐近或上述中性激发态的熵公式。本项目给出解析证明与内部交叉核查，尚未经外部同行评议。
