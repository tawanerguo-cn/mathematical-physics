# Haffnian 低能态数与自由能

[English](README.md) · [数学物理](../../README.zh-CN.md) › [专题 018](../../CONTENTS.zh-CN.md#family-018) · 分数量子霍尔效应 · 1 篇主文

1. [由局部剪切估计正能态数和自由能](低能态数与低温自由能.pdf) · [TeX](低能态数与低温自由能.tex) · [源稿](低能态数与低温自由能.md) · [English](en/01.pdf)

---

[主定理与证明](低能态数与低温自由能.md)　·　[选题](选题.md)　·　[文献和严格正谱计数的证明](文献核对.md)

固定磁通 $L=RN$，$R\ge2$。在任意扭角和最短周期有固定正下界的平坦环面上，对 Haffnian 亲本以及固定 $t$ 的多体变形，
$$
 \log\#\{0<E_n\le E\}\ge c\sqrt{NE},\quad
 C/N\le E\le c_0N.
$$
按重数计入，已经排除全部真正的零能态。相应低温范围 $C'/N\le T\le T_0$ 内，自由能密度 $F_N(T)/N\le-c'T^2$，熵密度 $S_N(T)/N\ge c'T$。这些不等式没有确定精确的热力学幂次。

[Jo 的计数](https://doi.org/10.5281/zenodo.25756578)和[前文的单模、原点证明](../017-Haffnian-low-energy-spectrum/README.md)利用动量及留数层。这里从许多位置分别施加微弱剪切，同时允许其他位置也在变形。以各处的粒子对信号检测发生形变的区域，即可给出熵下界。

- [二维剪切](复核/二维缓变势的单粒子剪切.md)和[细长环面剪切](复核/细长环面的单粒子剪切.md)分别控制斜率有界与允许纵向大斜率的情形。
- [逐位测量与态数下界](复核/逐位测量与态数下界.md)说明每次只读一个区域的测量也足以约束整个空间的维数。
- [文献核对第 4 节](文献核对.md)用磁平移将每个试探态与全部零模分离，保留同一能量范围。

## 引用

引用具体结论时，请注明篇名和所用版本的提交号。

```bibtex
@misc{mathphys2026018,
  title = {Haffnian 模型的低能态数与低温热力学},
  year = {2026},
  howpublished = {Mathematical Physics, 018},
  url = {https://github.com/tawanerguo-cn/mathematical-physics/tree/main/preprints/018-Haffnian-thermodynamics}
}
```
