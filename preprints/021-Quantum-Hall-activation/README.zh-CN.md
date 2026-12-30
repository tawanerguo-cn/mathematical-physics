# 量子霍尔模型的低温激活

[English](README.md) · [数学物理](../../README.zh-CN.md) › [专题 021](../../CONTENTS.zh-CN.md#family-021) · 分数量子霍尔效应 · 1 篇主文

1. [严格正能态的计数与低温激活界](严格正能态数与低温激活.pdf) · [TeX](严格正能态数与低温激活.tex) · [源稿](严格正能态数与低温激活.md) · [English](en/01.pdf)

---

[主定理与证明](严格正能态数与低温激活.md)　·　[选题](选题.md)　·　[文献和证据](文献核对.md)

球面费米 Laughlin $V_1$，以及球面和大平坦环面的费米 Moore–Read 三体模型，都有如下双边界。令 $d_N$ 为零模数，$D_N^+(E)$ 为不超过 $E$ 的严格正能态数，$L$ 为磁通，固定人数扇区的填充率有正下界且存在零模。则
$$
 \log(D_N^+(E)/d_N)\asymp E\log(L/E),\qquad E_*\le E\le e_*L .
$$
这里 $E_*$ 足够大，$e_*$ 足够小。低温中 $L^{-1}\log(Z_N/d_N)$、每磁通内能和扣除零模熵后的每磁通熵，各自在两个正的指数函数 $a e^{-A/T}, B e^{-b/T}$ 之间。指数常数未求到一致。

- [如何构造激发](复核/保持人数的局部激发.md)在最低朗道能级中移动局部轨道，整个过程保留总粒子数。适用的模型更广，含玻色子、可测正权重和部分无隙模型。
- [怎样只数正能态](复核/稀疏激发的位置与正谱计数.md)利用局部位置可以读出的信息。先把高能和精确零能部分都投掉，再对余下混态计熵。
- [为什么不能有更多低能态](复核/跨越致密点附近的配分函数上界.md)结合降能操作、精确零模数和带粒子数权重的配分函数，处理从亚临界到致密填充的所有尺寸。

相对照，[Haffnian 亲本](../018-Haffnian-thermodynamics/README.md)在致密填充时无此激活上界，但在二维极限仍有[零温熵密度消失](../020-Quantum-Hall-residual-entropy/README.md)。

## 引用

引用具体结论时，请注明篇名和所用版本的提交号。

```bibtex
@misc{mathphys2026021,
  title = {费米 Laughlin 与 Moore–Read 模型的低温激活},
  year = {2026},
  howpublished = {Mathematical Physics, 021},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/021-Quantum-Hall-activation}
}
```
