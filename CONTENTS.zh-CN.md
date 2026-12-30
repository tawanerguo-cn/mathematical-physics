# 数学物理手稿目录

[首页](README.zh-CN.md) · [总览 PDF](overview.zh-CN.pdf) · [English](CONTENTS.md)

**22 个专题，68 份主文。** 每个专题先列研究问题、条件与结论，随后列出各篇主文和摘要。点击专题名查看补充材料，点击篇名阅读 PDF。

| 研究方向 | 专题 | 主文 |
| :--- | :--- | ---: |
| [自旋链与纠缠](#spin-chains) | 001–005 | 9 |
| [平带、磁性与超导](#electrons) | 006–009 | 34 |
| [分数量子霍尔效应](#quantum-hall) | 010–021 | 22 |
| [微扰量子色动力学](#qcd) | 022 | 3 |

<a name="spin-chains"></a>

## 自旋链与纠缠

<a name="family-001"></a>

### [001. 形变 Fredkin 链的能隙与最低激发](preprints/001-Fredkin-chain/README.zh-CN.md)

在长 $`2n`$、带端点罚的 Fredkin 链上，固定形变参数 $`t>1`$。单色链的基态纠缠熵有界，多色链的半链熵随链长线性增长，两者的能隙却有相同的渐近式。最低激发含两个同向的未配对步，移动配对自旋越过它们时损失的路径面积决定了能隙的衰减速度。

- 001.01  **[高面积相的能隙上下界](preprints/001-Fredkin-chain/全谱隙证明.pdf)**<br>
  [PDF](preprints/001-Fredkin-chain/全谱隙证明.pdf) · [TeX](preprints/001-Fredkin-chain/全谱隙证明.tex) · [Markdown](preprints/001-Fredkin-chain/全谱隙证明.md) · [English PDF](preprints/001-Fredkin-chain/en/01.pdf)

  逐对搬运配对自旋，估计路径面积的损失，得到全空间能隙 $`-\log_t\Delta=n^2/2+n+O_t(1)`$。余项的界对所有颜色数一致。

- 001.02  **[最低激发的重数与能级分离](preprints/001-Fredkin-chain/最低一组能级.pdf)**<br>
  [PDF](preprints/001-Fredkin-chain/最低一组能级.pdf) · [TeX](preprints/001-Fredkin-chain/最低一组能级.tex) · [Markdown](preprints/001-Fredkin-chain/最低一组能级.md) · [English PDF](preprints/001-Fredkin-chain/en/02.pdf)

  对充分长的 $`s`$ 色链，第一正能级恰有 $`2s^2`$ 重，另有 $`s^2-1`$ 个态的能量渐近为能隙的两倍。其余能级与能隙之比至少随链长指数增长。

---

<a name="family-002"></a>

### [002. 形变 Motzkin 链的能隙与零磁化激发](preprints/002-Motzkin-chain/README.zh-CN.md)

固定形变参数 $`t>1`$，让 Motzkin 路径的基态振幅正比于 $`t^A`$，其中 $`A`$ 是路径面积。全链最低激发含一个未配对步，能隙的首项系数随链长以四为周期变化。若要求每种颜色的磁化分别为零，多色链的最低激发由首尾自旋的颜色叠加决定，其半链纠缠熵服从体积律。

- 002.01  **[奇偶链长下的全谱隙与四周期系数](preprints/002-Motzkin-chain/全谱隙与奇偶系数.pdf)**<br>
  [PDF](preprints/002-Motzkin-chain/全谱隙与奇偶系数.pdf) · [TeX](preprints/002-Motzkin-chain/全谱隙与奇偶系数.tex) · [Markdown](preprints/002-Motzkin-chain/全谱隙与奇偶系数.md) · [English PDF](preprints/002-Motzkin-chain/en/01.pdf)

  对总长 $`N`$ 的链，求出 $`-\log_t\Delta_N=N^2/4+N+O(1)`$ 中的四周期修正。单位端点罚与硬边界给出相同的首项，充分长时第一正能级均为 $`2s`$ 重，其中 $`s`$ 是颜色数。

- 002.02  **[逐色零磁化的第一激发态与半链熵](preprints/002-Motzkin-chain/零磁化激发态与纠缠.pdf)**<br>
  [PDF](preprints/002-Motzkin-chain/零磁化激发态与纠缠.pdf) · [TeX](preprints/002-Motzkin-chain/零磁化激发态与纠缠.tex) · [Markdown](preprints/002-Motzkin-chain/零磁化激发态与纠缠.md) · [English PDF](preprints/002-Motzkin-chain/en/02.pdf)

  对带单位端点罚的长链，颜色数 $`s\ge2`$ 时第一中性激发恰有 $`s-1`$ 重。由首尾自旋的颜色叠加求出半链熵的常数项，证明双色时激发态与基态的熵差趋于零。

---

<a name="family-003"></a>

### [003. 临界 Fredkin 与 Motzkin 链的低能态](preprints/003-Critical-path-chains/README.zh-CN.md)

临界点附近的局部移动很少改变长弧的分布。用弧长构造试探态，再对多个长度尺度取平均，得到两种开链的能隙上界 $`C/(N^3\log N)`$。该界在 $`\lvert\log t\rvert=O(N^{-3/2})`$ 的范围内一致成立，也适用于硬边界，精确的动力学指数仍待确定。

- 003.01  **[开链能隙的三次幂上界与低能态计数](preprints/003-Critical-path-chains/三次幂上界.pdf)**<br>
  [PDF](preprints/003-Critical-path-chains/三次幂上界.pdf) · [TeX](preprints/003-Critical-path-chains/三次幂上界.tex) · [Markdown](preprints/003-Critical-path-chains/三次幂上界.md) · [English PDF](preprints/003-Critical-path-chains/en/01.pdf)

  用弧长平方和构造试探态，证明临界点附近的开链能隙至多为 $`C/N^3`$。多色链至少有 $`\exp(c\sqrt N)`$ 个正能态的能量低于 $`C/N^{5/2}`$。

- 003.02  **[周期链上两个未配对步的动量与能量](preprints/003-Critical-path-chains/周期链的两个未配对步.pdf)**<br>
  [PDF](preprints/003-Critical-path-chains/周期链的两个未配对步.pdf) · [TeX](preprints/003-Critical-path-chains/周期链的两个未配对步.tex) · [Markdown](preprints/003-Critical-path-chains/周期链的两个未配对步.md) · [English PDF](preprints/003-Critical-path-chains/en/02.pdf)

  在临界环上，按格点奇偶或颜色区分两个未配对下降步。Fredkin 链在动量 $`\pi`$、多色 Motzkin 链在动量零处，均有能量至多为 $`C/(N^3\log N)`$ 的正能态。

---

<a name="family-004"></a>

### [004. 直接产生最大纠缠对的开链](preprints/004-Entangled-pair-chains/README.zh-CN.md)

用一个最近邻投影把两格空态与最大纠缠对耦合，保留交换、端点和异色峰罚。多色链有指数多个零能态，整个零空间上方的能隙仍有逆多项式下界。将全空态投影到零空间，所得基态的半链熵按链长的平方根增长，而从零空间均匀抽取的纯态通常服从体积律。

- 004.01  **[完整零空间上方的能隙](preprints/004-Entangled-pair-chains/全谱隙证明.pdf)**<br>
  [PDF](preprints/004-Entangled-pair-chains/全谱隙证明.pdf) · [TeX](preprints/004-Entangled-pair-chains/全谱隙证明.tex) · [Markdown](preprints/004-Entangled-pair-chains/全谱隙证明.md) · [English PDF](preprints/004-Entangled-pair-chains/en/01.pdf)

  对每条配对弧选取颜色基，把哈密顿量分解为路径图上的算子。利用保持均匀分布的路径缩短规则，得到第一正能量的下界 $`cN^{-15/2}`$，上界为 $`C/(N^3\log N)`$。

- 004.02  **[零能态的计数与纠缠分布](preprints/004-Entangled-pair-chains/零模与纠缠.pdf)**<br>
  [PDF](preprints/004-Entangled-pair-chains/零模与纠缠.pdf) · [TeX](preprints/004-Entangled-pair-chains/零模与纠缠.tex) · [Markdown](preprints/004-Entangled-pair-chains/零模与纠缠.md) · [English PDF](preprints/004-Entangled-pair-chains/en/02.pdf)

  消去平步和处于指定颜色态的相邻配对，按剩余序列分类，求出零能级的简并度。多色链的同一基态空间既含各切口熵都有界的态，也含半链熵随链长线性增长的态。

---

<a name="family-005"></a>

### [005. 全谱相同、基态纠缠不同的自旋链](preprints/005-Isospectral-spin-chains/README.zh-CN.md)

构造两条最近邻自旋链，只改变局域投影中允许的一个颜色方向。对每个有限链长，两条链在逐色总荷的每个扇区内都有相同的能级与重数。固定形变参数 $`t>1`$ 时，一条链的唯一基态在任意切口的纠缠熵都有界，另一条链的唯一基态却有随链长线性增长的半链熵。

- 005.01  **[逐键酉等价与基态的纠缠律](preprints/005-Isospectral-spin-chains/等谱与纠缠.pdf)**<br>
  [PDF](preprints/005-Isospectral-spin-chains/等谱与纠缠.pdf) · [TeX](preprints/005-Isospectral-spin-chains/等谱与纠缠.tex) · [Markdown](preprints/005-Isospectral-spin-chains/等谱与纠缠.md) · [English PDF](preprints/005-Isospectral-spin-chains/en/01.pdf)

  在每条匹配弧上旋转颜色，构造同时变换所有局域投影的酉算子。以固定保真度用矩阵乘积态逼近两个基态时，所需的最小键维数在一条链上有界，在另一条链上随链长指数增长。

---

<a name="electrons"></a>

## 平带、磁性与超导

<a name="family-006"></a>

### [006. 二维平带超导体的多体能隙与磁通响应](preprints/006-Flat-band-superconductivity/README.zh-CN.md)

在两个二维吸引 Hubbard 模型中，只保留下带投影后的自旋密度差平方项。对充分大的有限环面，两种自旋的电子数相等且下带非空、未满时，零磁通多体能隙精确等于一对电子的能隙。固定填充率后，基态能量与电子扭角到最近的 $`\pi`$ 整数倍的距离平方同阶。

- 006.01  **[下带投影的局域性与轨道重叠](preprints/006-Flat-band-superconductivity/投影与重叠图.pdf)**<br>
  [PDF](preprints/006-Flat-band-superconductivity/投影与重叠图.pdf) · [TeX](preprints/006-Flat-band-superconductivity/投影与重叠图.tex) · [Markdown](preprints/006-Flat-band-superconductivity/投影与重叠图.md) · [English PDF](preprints/006-Flat-band-superconductivity/en/01.pdf)

  证明两种模型的投影轨道可由重叠幅度有统一下界的短边连通。奇数边长的棋盘格模型穿入磁通后，直接投影的四费米项与密度差平方项之间会多出轨道势。

- 006.02  **[多体能隙与有限扭角下的基态能量](preprints/006-Flat-band-superconductivity/全谱与有限磁通.pdf)**<br>
  [PDF](preprints/006-Flat-band-superconductivity/全谱与有限磁通.pdf) · [TeX](preprints/006-Flat-band-superconductivity/全谱与有限磁通.tex) · [Markdown](preprints/006-Flat-band-superconductivity/全谱与有限磁通.md) · [English PDF](preprints/006-Flat-band-superconductivity/en/02.pdf)

  比较沿不同路径绕环的轨道跃迁，证明边长 $`L`$ 的系统在零磁通下能隙为 $`L^{-2}`$ 阶。对全部电子扭角给出基态能量的上下界，确定零能点及能量对填充率的依赖。

- 006.03  **[单对色散与能隙的有限尺寸展开](preprints/006-Flat-band-superconductivity/单对色散与常数.pdf)**<br>
  [PDF](preprints/006-Flat-band-superconductivity/单对色散与常数.pdf) · [TeX](preprints/006-Flat-band-superconductivity/单对色散与常数.tex) · [Markdown](preprints/006-Flat-band-superconductivity/单对色散与常数.md) · [English PDF](preprints/006-Flat-band-superconductivity/en/03.pdf)

  在棋盘格模型和几何参数 $`\xi=1`$ 的可调平带模型中，对每个 $`L\ge3`$，单对最低激发恰好来自四个最短的非零动量。由长波色散求出能隙的 $`L^{-2}`$ 和 $`L^{-4}`$ 项。

- 006.04  **[从单对能隙到任意填充的低能谱](preprints/006-Flat-band-superconductivity/单对等隙与多对低能谱.pdf)**<br>
  [PDF](preprints/006-Flat-band-superconductivity/单对等隙与多对低能谱.pdf) · [TeX](preprints/006-Flat-band-superconductivity/单对等隙与多对低能谱.tex) · [Markdown](preprints/006-Flat-band-superconductivity/单对等隙与多对低能谱.md) · [English PDF](preprints/006-Flat-band-superconductivity/en/04.pdf)

  排除电子对聚集形成更低能态的可能，证明环面充分大时各内部填充的多体隙及重数与单对相同。按 $`L^2`$ 放大后，多对低能谱连同重数趋于按玻色统计计数的二次色散之和。

---

<a name="family-007"></a>

### [007. 量子霍尔铁磁体的能隙与带电自旋纹理](preprints/007-Quantum-Hall-ferromagnets/README.zh-CN.md)

在填充一的球面最低朗道能级中，取零厚度电子层和库仑排斥，记磁长处的库仑能为 $`g`$，磁通量子数为 $`m`$。零塞曼劈裂时，电荷隙趋于 $`g\sqrt{\pi/8}`$，中性隙按 $`1/m`$ 消失。固定充分小的正劈裂时，两个同号电荷可以束缚，弱劈裂极限下的最优纹理具有环形电荷分布。

- 007.01  **[填充一处的电荷隙与中性隙](preprints/007-Quantum-Hall-ferromagnets/电荷隙与中性隙.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/电荷隙与中性隙.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/电荷隙与中性隙.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/电荷隙与中性隙.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/01.pdf)

  在零塞曼劈裂下，同一球面上加、减一个电子的能量代价之和始终大于磁长处库仑能的一半。扣除整个铁磁基态多重态后，第一中性激发能却随磁通量子数的倒数趋于零。

- 007.02  **[从轨道占据数求电荷隙的精确极限](preprints/007-Quantum-Hall-ferromagnets/电荷隙的精确极限.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/电荷隙的精确极限.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/电荷隙的精确极限.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/电荷隙的精确极限.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/02.pdf)

  沿任意方向逐个加入空间轨道，相邻的累计电荷偏差不可能异号。利用这一整数约束对所有多体态给出能量下界，结合试探态上界，确定电荷隙与库仑能之比趋于 $`\sqrt{\pi/8}`$。

- 007.03  **[球面带电纹理的有限尺寸能量](preprints/007-Quantum-Hall-ferromagnets/带电试探态.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/带电试探态.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/带电试探态.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/带电试探态.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/03.pdf)

  在同一磁通和半径下，为多一个电子和少一个电子的体系分别构造带电纹理。直接计算两个斯莱特行列式的库仑能，得到有限球面的电荷隙上界，并分离出均匀净电荷的静电贡献。

- 007.04  **[稀释极限下的单位电荷能量](preprints/007-Quantum-Hall-ferromagnets/稀释电荷的能量.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/稀释电荷的能量.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/稀释电荷的能量.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/稀释电荷的能量.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/04.pdf)

  设磁通量子数为 $`m`$，净电荷数为 $`d=o(m)`$。扣除均匀静电能和线性化学势项后，每单位电荷的最低代价趋于磁长处库仑能的 $`\sqrt{\pi/32}`$ 倍，即使 $`d`$ 比 $`\sqrt m`$ 增长得更快也成立。

- 007.05  **[单自旋波的精确色散](preprints/007-Quantum-Hall-ferromagnets/单自旋波.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/单自旋波.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/单自旋波.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/单自旋波.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/05.pdf)

  将单次自旋翻转写成轨道矩阵，得到任意有限磁通下的全部单波能量，并证明能量随轨道角动量严格增加。除去整体自旋旋转后，最低单波的轨道角动量为一。

- 007.06  **[多自旋波与完整中性低能谱](preprints/007-Quantum-Hall-ferromagnets/中性低能谱.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/中性低能谱.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/中性低能谱.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/中性低能谱.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/06.pdf)

  把激发能乘以磁通量子数 $`m`$ 后，固定低能窗口内的谱按重数收敛到球谐模式的能量之和。由此排除更低的多翻转激发，证明充分大的球面上第一中性能级恰有 $`3m`$ 个态。

- 007.07  **[单电荷近基态的径向自旋纹理](preprints/007-Quantum-Hall-ferromagnets/单电荷的球面自旋纹理.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/单电荷的球面自旋纹理.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/单电荷的球面自旋纹理.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/单电荷的球面自旋纹理.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/07.pdf)

  零劈裂时，若单电荷态高出基态的能量为 $`o(g/\sqrt m)`$，宏观自旋场只能是径向纹理经正交变换后的概率混合，取向由电荷符号决定。将误差放宽到 $`O(g/\sqrt m)`$，总自旋密度就可能非零。

- 007.08  **[单电荷的共形纹理与磁化曲线](preprints/007-Quantum-Hall-ferromagnets/静电尺度的变分极限与磁化曲线.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/静电尺度的变分极限与磁化曲线.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/静电尺度的变分极限与磁化曲线.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/静电尺度的变分极限与磁化曲线.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/08.pdf)

  在球面静电能尺度上，单电荷的宏观自旋纹理由共形或反共形双射描述，局部面积的伸缩决定电荷密度。固定磁化强度下的最低静电能严格凸，由此确定相应弱场下的磁化曲线。

- 007.09  **[多电荷的有理映射与同号束缚](preprints/007-Quantum-Hall-ferromagnets/多电荷的变分极限与双电荷束缚.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/多电荷的变分极限与双电荷束缚.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/多电荷的变分极限与双电荷束缚.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/多电荷的变分极限与双电荷束缚.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/09.pdf)

  净电荷数固定时，球面静电能尺度上的自旋纹理由相应次数的有理或反有理映射描述。若塞曼劈裂按 $`m^{-3/2}`$ 缩小，两个同号电荷在比例系数充分小时分开，在系数充分大时束缚。

- 007.10  **[固定弱塞曼劈裂下的同号电荷束缚](preprints/007-Quantum-Hall-ferromagnets/固定物理劈裂下的同号电荷束缚.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/固定物理劈裂下的同号电荷束缚.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/固定物理劈裂下的同号电荷束缚.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/固定物理劈裂下的同号电荷束缚.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/10.pdf)

  固定每次自旋翻转的能量代价，再令球面增大。只要这一代价为正且相对库仑能充分小，把两个同号电荷放在同一球面就比分置于两个相同球面更省能，节省的能量有严格正的下界。

- 007.11  **[无穷平面上的带电束缚本征态](preprints/007-Quantum-Hall-ferromagnets/平面双电荷和三电荷的束缚本征态.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/平面双电荷和三电荷的束缚本征态.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/平面双电荷和三电荷的束缚本征态.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/平面双电荷和三电荷的束缚本征态.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/11.pdf)

  固定充分小的正塞曼劈裂并分离整体磁平移后，净电荷绝对值为一、二、三个单位时，内部基态均为有限重的孤立本征态。相对距离具有指数尾，本质谱从基态上方一次劈裂处开始。

- 007.12  **[多电荷的弱劈裂能量与翻转数](preprints/007-Quantum-Hall-ferromagnets/多电荷的弱劈裂精确首项.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/多电荷的弱劈裂精确首项.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/多电荷的弱劈裂精确首项.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/多电荷的弱劈裂精确首项.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/12.pdf)

  固定净电荷数 $`k\ge2`$，无量纲劈裂 $`\tau`$ 趋零且球面远大于纹理时，能量修正为 $`\tau^{1/3}`$ 阶，最优翻转数为 $`\tau^{-2/3}`$ 阶。两者的系数由同一个平面有理函数变分问题决定。

- 007.13  **[双电荷的最优形状与能量系数](preprints/007-Quantum-Hall-ferromagnets/双电荷的最优形状与精确系数.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/双电荷的最优形状与精确系数.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/双电荷的最优形状与精确系数.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/双电荷的最优形状与精确系数.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/13.pdf)

  在弱劈裂首项的变分问题中，两个极点重合时能量最低，任何非零的缩放后间距都会提高能量。这个唯一的最优形状具有环形电荷密度，并给出能量和翻转数的精确首项系数。

- 007.14  **[从两点关联和位置测量识别双电荷纹理](preprints/007-Quantum-Hall-ferromagnets/双电荷基态的可观测轮廓.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/双电荷基态的可观测轮廓.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/双电荷基态的可观测轮廓.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/双电荷基态的可观测轮廓.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/14.pdf)

  在弱劈裂的双电荷近基态中，即使平均电荷密度均匀，两点关联仍能显示内部形状。一次测量向下电子和向上空穴的位置，两类粒子的归一化分布依概率趋于以同一点为中心的共同径向轮廓。

- 007.15  **[双电荷纹理中净电荷的高斯涨落](preprints/007-Quantum-Hall-ferromagnets/双电荷净电荷的高斯涨落.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/双电荷净电荷的高斯涨落.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/双电荷净电荷的高斯涨落.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/双电荷净电荷的高斯涨落.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/15.pdf)

  用同一次位置测量估计纹理中心后，弱劈裂下双电荷近基态的平滑净电荷读数趋于高斯场。测量全部电子与在电子空穴表象中分别测量两类载流子，所得环形均值相同，协方差不同。

- 007.16  **[单电荷的对数修正与双电荷束缚能](preprints/007-Quantum-Hall-ferromagnets/单电荷的对数修正与双电荷束缚能.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/单电荷的对数修正与双电荷束缚能.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/单电荷的对数修正与双电荷束缚能.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/单电荷的对数修正与双电荷束缚能.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/16.pdf)

  弱劈裂下，球面大小和自旋翻转代价共同限制单电荷纹理的长尾。对两种截断尺度的任意相对大小，求出能量修正三次方中的对数和双重对数项，进而确定同号双电荷束缚能的前两项。

- 007.17  **[单电荷远场的交换能与弱劈裂展开](preprints/007-Quantum-Hall-ferromagnets/单电荷的远场交换能与常数项.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/单电荷的远场交换能与常数项.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/单电荷的远场交换能与常数项.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/单电荷的远场交换能与常数项.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/17.pdf)

  截短单电荷自旋纹理的长尾会增加交换能，使无穷平面上能量修正三次方的归一化展开中，常数项增加 $`3`$，达到约 $`-3.44152`$。对有限球面，还给出球面大小和外场同时限制长尾时的过渡公式。

- 007.18  **[固定翻转数的单电荷能量与球面修正](preprints/007-Quantum-Hall-ferromagnets/规定翻转数时单电荷能量的常数项.pdf)**<br>
  [PDF](preprints/007-Quantum-Hall-ferromagnets/规定翻转数时单电荷能量的常数项.pdf) · [TeX](preprints/007-Quantum-Hall-ferromagnets/规定翻转数时单电荷能量的常数项.tex) · [Markdown](preprints/007-Quantum-Hall-ferromagnets/规定翻转数时单电荷能量的常数项.md) · [English PDF](preprints/007-Quantum-Hall-ferromagnets/en/18.pdf)

  从填充一移去一个电子，规定翻转数趋于无穷而占轨道总数的比例趋于零。将试探态投影到指定翻转数，得到最低库仑能修正平方的渐近展开，确定纹理长尾延伸到整个球面时的常数项。

---

<a name="family-008"></a>

### [008. 近乎平带 Hubbard 铁磁体的稳定性与自旋波](preprints/008-Nearly-flat-band-ferromagnetism/README.zh-CN.md)

在装饰方格的排斥 Hubbard 模型中，每个原胞平均放一个电子，保留全部能带。充分弱且与自旋无关的短程扰动即使引入无序和能带混合，也保留饱和铁磁基态与正电荷隙。对充分大的有限系统，固定粒子数的最低激发能精确等于同一无序样本的单次自旋翻转能隙。

- 008.01  **[饱和铁磁性的稳定性与电荷隙](preprints/008-Nearly-flat-band-ferromagnetism/全局稳定性与能隙.pdf)**<br>
  [PDF](preprints/008-Nearly-flat-band-ferromagnetism/全局稳定性与能隙.pdf) · [TeX](preprints/008-Nearly-flat-band-ferromagnetism/全局稳定性与能隙.tex) · [Markdown](preprints/008-Nearly-flat-band-ferromagnetism/全局稳定性与能隙.md) · [English PDF](preprints/008-Nearly-flat-band-ferromagnetism/en/01.pdf)

  对轨道重叠图连通且每个格点均有非零投影的孤立最低平带，用单占据偏差控制扰动带来的动能收益。证明弱扰动下的铁磁基态有正电荷隙，固定粒子数的激发能隙为 $`L^{-2}`$ 阶。

- 008.02  **[单次自旋翻转与多自旋波的低能谱](preprints/008-Nearly-flat-band-ferromagnetism/单翻转等隙与低能计数.pdf)**<br>
  [PDF](preprints/008-Nearly-flat-band-ferromagnetism/单翻转等隙与低能计数.pdf) · [TeX](preprints/008-Nearly-flat-band-ferromagnetism/单翻转等隙与低能计数.tex) · [Markdown](preprints/008-Nearly-flat-band-ferromagnetism/单翻转等隙与低能计数.md) · [English PDF](preprints/008-Nearly-flat-band-ferromagnetism/en/02.pdf)

  证明最低激发的总自旋比饱和值小一，并确定全空间重数。固定总自旋亏损后，各低能级可按重数与同一无序样本的单翻转能量之和逐项配对。

- 008.03  **[多自旋波能量相加的有限尺寸误差](preprints/008-Nearly-flat-band-ferromagnetism/多波能量的定量误差.pdf)**<br>
  [PDF](preprints/008-Nearly-flat-band-ferromagnetism/多波能量的定量误差.pdf) · [TeX](preprints/008-Nearly-flat-band-ferromagnetism/多波能量的定量误差.tex) · [Markdown](preprints/008-Nearly-flat-band-ferromagnetism/多波能量的定量误差.md) · [English PDF](preprints/008-Nearly-flat-band-ferromagnetism/en/03.pdf)

  估计自旋翻转彼此靠近及低能态与高能态混合的影响，将固定低能级的配对误差控制在 $`O(L^{-4}\log L)`$ 内。这个界对无序样本一致，允许不同候选能量任意接近。

---

<a name="family-009"></a>

### [009. 二聚化 Lieb 格子的超导响应与低能谱](preprints/009-Lieb-lattice-superconductivity/README.zh-CN.md)

二聚化 Lieb 格子的平带没有单粒子色散，弱吸引怎样使电子对承载电流？在保留全部三条能带的 Hubbard 模型中，固定充分弱的吸引作用和平带内部填充，零温超流刚度正定，静态横向响应为正。单电子激发有隙，最低中性激发能却与系统边长的平方成反比。

- 009.01  **[零温超流刚度与静态横向响应](preprints/009-Lieb-lattice-superconductivity/超流刚度与静态横向响应.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/超流刚度与静态横向响应.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/超流刚度与静态横向响应.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/超流刚度与静态横向响应.md) · [English PDF](preprints/009-Lieb-lattice-superconductivity/en/01.pdf)

  对任意固定的平带内部填充分数 $`\nu`$，零温超流刚度等于单自旋波色散在零动量处的曲率矩阵乘以 $`4\nu(1-\nu)`$。从非零波矢取长波极限，沿任意方向都得到正的静态横向响应。

- 009.02  **[计入带间跃迁的两体有效算符](preprints/009-Lieb-lattice-superconductivity/两体有效算符的严格构造.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/两体有效算符的严格构造.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/两体有效算符的严格构造.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/两体有效算符的严格构造.md) · [English PDF](preprints/009-Lieb-lattice-superconductivity/en/02.pdf)

  在任意跨胞键相位下，用谱流同时分离参考基态和单次自旋翻转的低能子空间。所得两体算符精确再现这组激发能，弱耦合展开的余项及其各固定阶场导数都有与体积无关的界。

- 009.03  **[拆对能隙与半填充电荷隙](preprints/009-Lieb-lattice-superconductivity/单电子隙与电荷隙.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/单电子隙与电荷隙.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/单电子隙与电荷隙.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/单电子隙与电荷隙.md) · [English PDF](preprints/009-Lieb-lattice-superconductivity/en/03.pdf)

  采用中心化相互作用时，平带内部平衡填充下加减一个电子和固定总数拆开一对电子的最低代价，首项分别为 $`U/4`$ 和 $`U/2`$。粒子空穴变换把同一估计转为半填充排斥模型的电荷隙。

- 009.04  **[有限磁通下的能垒与渐近半周期](preprints/009-Lieb-lattice-superconductivity/有限磁通与半周期.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/有限磁通与半周期.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/有限磁通与半周期.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/有限磁通与半周期.md) · [English PDF](preprints/009-Lieb-lattice-superconductivity/en/04.pdf)

  对任意电子扭角，基态能量相对最近谷底的增量与扭角偏差的平方同阶。固定内部填充分数时，相邻谷底间的能垒在大体积极限下保持为正，磁通响应渐近具有 $`hc/(2e)`$ 周期。

- 009.05  **[中性激发的四重简并与多波能级](preprints/009-Lieb-lattice-superconductivity/中性隙与多波能级.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/中性隙与多波能级.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/中性隙与多波能级.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/中性隙与多波能级.md) · [English PDF](preprints/009-Lieb-lattice-superconductivity/en/05.pdf)

  在充分大的有限环面上，所有内部填充的第一中性激发能精确相等且四重简并。超流刚度决定其 $`L^{-2}`$ 阶系数，各个非零动量的多重集给出同一尺度上全部低能级的渐近值和重数。

- 009.06  **[隙内光学谱线的偏振选择定则](preprints/009-Lieb-lattice-superconductivity/光学隙内的集体模.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/光学隙内的集体模.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/光学隙内的集体模.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/光学隙内的集体模.md) · [English PDF](preprints/009-Lieb-lattice-superconductivity/en/06.pdf)

  边轨道位于几何中点时，在拆对阈值以下给定的正频窗口内，沿 $`(1,-1)`$ 偏振恰有一条吸收线，沿 $`(1,1)`$ 偏振没有吸收。将边轨道向胞中心移动，途中恰有一个位置使谱线消失。

- 009.07  **[单电子极点的色散与单空穴基态](preprints/009-Lieb-lattice-superconductivity/单电子谱与单空穴基态.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/单电子谱与单空穴基态.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/单电子谱与单空穴基态.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/单电子谱与单空穴基态.md) · [English PDF](preprints/009-Lieb-lattice-superconductivity/en/07.pdf)

  在每个动量下，加减电子的低能谱各有一个极点，峰位相同，带间虚跃迁产生 $`U^2/t`$ 阶的非零带宽。强二聚化时，这支色散有两个非退化极小点，最低值就是奇电子体系的激发阈值。

- 009.08  **[单空穴基态的全空间能量下界](preprints/009-Lieb-lattice-superconductivity/单空穴的多体变分下界.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/单空穴的多体变分下界.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/单空穴的多体变分下界.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/单空穴的多体变分下界.md) · [English PDF](preprints/009-Lieb-lattice-superconductivity/en/08.pdf)

  在强二聚化和弱排斥下，从半填充移去一个电子，单空穴色散在允许动量上的最低值给出精确的基态能量代价。附加自旋波不能降低这一阈值，所有基态的总自旋均为 $`(M-1)/2`$，其中 $`M`$ 为晶胞数。

- 009.09  **[低温自由能与平带边缘的稀释极限](preprints/009-Lieb-lattice-superconductivity/低温自由能与稀释极限.pdf)**<br>
  [PDF](preprints/009-Lieb-lattice-superconductivity/低温自由能与稀释极限.pdf) · [TeX](preprints/009-Lieb-lattice-superconductivity/低温自由能与稀释极限.tex) · [Markdown](preprints/009-Lieb-lattice-superconductivity/低温自由能与稀释极限.md) · [English PDF](preprints/009-Lieb-lattice-superconductivity/en/09.pdf)

  先取热力学极限再降温，固定内部填充时，每胞正则自由能相对基态能量的下降量正比于 $`T^2`$，系数由单自旋波刚度决定。填充随温度接近平带边缘时，一个统一的过渡函数给出首项。

---

<a name="quantum-hall"></a>

## 分数量子霍尔效应

<a name="family-010"></a>

### [010. 闭曲面上费米三体模型的能隙](preprints/010-Three-body-gaps/README.zh-CN.md)

费米 Moore–Read 模型中，与全部零模正交的态能否有任意低的能量？在均匀场下，借助 Seidel 与 Tang 的平面证书，证明充分大的局部趋平闭曲面上正谱底至少为 $`0.021973974496`$。下界对所有粒子数和边界扭角同时成立。

- 010.01  **[从平面证书到闭曲面的三体正隙](preprints/010-Three-body-gaps/闭曲面上的费米三体正隙.pdf)**<br>
  [PDF](preprints/010-Three-body-gaps/闭曲面上的费米三体正隙.pdf) · [TeX](preprints/010-Three-body-gaps/闭曲面上的费米三体正隙.tex) · [Markdown](preprints/010-Three-body-gaps/闭曲面上的费米三体正隙.md) · [English PDF](preprints/010-Three-body-gaps/en/01.pdf)

  比较曲面与平面的局部全纯投影核，分别控制三体接触和正交投影之和的正谱底。磁场缓变且有一致正上下界时，投影下界不变，接触下界乘以最小相对场强的五次方。

---

<a name="family-011"></a>

### [011. 环面上的三体零模与准空穴输运](preprints/011-Torus-zero-modes/README.zh-CN.md)

在任意平坦环面上，对任意边界扭角，从费米 Moore–Read 三体接触条件构造全部零模。半填充且至少有三个电子时，偶数电子有六个零模，奇数电子有两个。增加磁通后，按钉扎的准空穴数目计算简并度，并由零模丛的陈特征求出移动准空穴时的平均泵电荷。

- 011.01  **[环面上三体零模的构造与计数](preprints/011-Torus-zero-modes/任意环面上零模的完备性.pdf)**<br>
  [PDF](preprints/011-Torus-zero-modes/任意环面上零模的完备性.pdf) · [TeX](preprints/011-Torus-zero-modes/任意环面上零模的完备性.tex) · [Markdown](preprints/011-Torus-zero-modes/任意环面上零模的完备性.md) · [English PDF](preprints/011-Torus-zero-modes/en/01.pdf)

  对互不相交的电子对依次取留数，再从留数重建波函数。由此求出无钉扎、部分钉扎和全部钉扎时的零模数，位置重合时按重数施加导数条件。

- 011.02  **[环面零模丛的陈特征与电荷泵](preprints/011-Torus-zero-modes/准空穴与扭转的陈特征.pdf)**<br>
  [PDF](preprints/011-Torus-zero-modes/准空穴与扭转的陈特征.pdf) · [TeX](preprints/011-Torus-zero-modes/准空穴与扭转的陈特征.tex) · [Markdown](preprints/011-Torus-zero-modes/准空穴与扭转的陈特征.md) · [English PDF](preprints/011-Torus-zero-modes/en/02.pdf)

  计算准空穴位置与边界扭角共同变化时的陈特征。余磁通 $`0<s<N`$ 且全部 $`2s`$ 枚准空穴钉扎时，对零模等权、对相应扭角平均，单枚准空穴无碰撞地正绕一周绝热泵出 $`+e/4`$。

---

<a name="family-012"></a>

### [012. 高亏格曲面上的三体零模与拓扑简并](preprints/012-Higher-genus-zero-modes/README.zh-CN.md)

在亏格 $`g\ge2`$ 的光滑闭曲面上，费米 Moore–Read 基态数如何随亏格与电子数的奇偶性变化？余磁通为 $`s\ge0`$、电子数 $`N\ge2g+\max(g,s)`$ 时，求出固定全部 $`2s`$ 枚准空穴的简并度，以及各个把手上的平均霍尔电导。

- 012.01  **[从电子配对条件推导高亏格基态数](preprints/012-Higher-genus-zero-modes/从三体核证明拓扑简并.pdf)**<br>
  [PDF](preprints/012-Higher-genus-zero-modes/从三体核证明拓扑简并.pdf) · [TeX](preprints/012-Higher-genus-zero-modes/从三体核证明拓扑简并.tex) · [Markdown](preprints/012-Higher-genus-zero-modes/从三体核证明拓扑简并.md) · [English PDF](preprints/012-Higher-genus-zero-modes/en/01.pdf)

  配对核单独不存在时，未配对电子占满特定轨道即可消去留数障碍。无准空穴且 $`N\ge3g`$ 时，零模数恰为 $`2^{2g-1}(2^g+(-1)^N)`$，允许任意平坦扭转。

- 012.02  **[准空穴位置与边界扭转的联合陈特征](preprints/012-Higher-genus-zero-modes/准空穴位置与扭转的联合陈特征.pdf)**<br>
  [PDF](preprints/012-Higher-genus-zero-modes/准空穴位置与扭转的联合陈特征.pdf) · [TeX](preprints/012-Higher-genus-zero-modes/准空穴位置与扭转的联合陈特征.tex) · [Markdown](preprints/012-Higher-genus-zero-modes/准空穴位置与扭转的联合陈特征.md) · [English PDF](preprints/012-Higher-genus-zero-modes/en/02.pdf)

  计算零模丛的全部陈特征，包括准空穴相撞的贡献。在整个零空间取等权初态并对相应扭角平均，单枚准空穴沿任一把手的基本周期无碰撞地正绕一周，绝热泵出 $`+e/4`$。

---

<a name="family-013"></a>

### [013. 移动一枚准空穴的局部贝里群](preprints/013-Quasihole-Berry-holonomy/README.zh-CN.md)

在有限平坦环面的费米 Moore–Read 模型中，取 $`N\ge3`$ 个电子、$`2N+1`$ 个磁通量子，固定边界扭角和两枚准空穴中的一枚。另一枚只在避开它的任意小圆盘内运动，闭路贝里输运就能实现八维零空间中的全部酉变换。圆盘缩小时，最坏情形所需的路径长度按幂律增长。

- 013.01  **[小圆盘内的闭路如何实现整个酉群](preprints/013-Quasihole-Berry-holonomy/移动一枚准空穴的局部酉群.pdf)**<br>
  [PDF](preprints/013-Quasihole-Berry-holonomy/移动一枚准空穴的局部酉群.pdf) · [TeX](preprints/013-Quasihole-Berry-holonomy/移动一枚准空穴的局部酉群.tex) · [Markdown](preprints/013-Quasihole-Berry-holonomy/移动一枚准空穴的局部酉群.md) · [English PDF](preprints/013-Quasihole-Berry-holonomy/en/01.pdf)

  从零模丛的次数和不可分解性出发，证明盘内闭路的物理贝里输运恰好组成 $`U(8)`$。路径允许反复绕行，绝热极限在固定有限体系中逐条路径取。

- 013.02  **[圆盘缩小时的最短闭路长度](preprints/013-Quasihole-Berry-holonomy/小圆盘内的路径长度律.pdf)**<br>
  [PDF](preprints/013-Quasihole-Berry-holonomy/小圆盘内的路径长度律.pdf) · [TeX](preprints/013-Quasihole-Berry-holonomy/小圆盘内的路径长度律.tex) · [Markdown](preprints/013-Quasihole-Berry-holonomy/小圆盘内的路径长度律.md) · [English PDF](preprints/013-Quasihole-Berry-holonomy/en/02.pdf)

  固定体系与盘心，设 $`m`$ 为曲率展开的系数生成整个酉李代数所需的最低阶数。半径 $`\rho`$ 趋零时，在所有目标酉变换中，最短闭路长度的上确界按 $`\rho^{-(m+1)}`$ 增长。

---

<a name="family-014"></a>

### [014. Read–Rezayi 多体零模与曲面响应](preprints/014-Read-Rezayi-zero-modes/README.zh-CN.md)

在环面和高亏格曲面上，考察 Read–Rezayi 模型的多体接触条件何时给出融合规则预言的全部基态。在指定磁通和粒子数范围内，证明含互异准空穴标记的简并公式。让曲面形状、边界扭角和标记位置共同变化，还可由零模丛的陈特征求出平均输运。

- 014.01  **[从多体接触条件证明融合简并公式](preprints/014-Read-Rezayi-zero-modes/从多体接触核证明融合简并.pdf)**<br>
  [PDF](preprints/014-Read-Rezayi-zero-modes/从多体接触核证明融合简并.pdf) · [TeX](preprints/014-Read-Rezayi-zero-modes/从多体接触核证明融合简并.tex) · [Markdown](preprints/014-Read-Rezayi-zero-modes/从多体接触核证明融合简并.md) · [English PDF](preprints/014-Read-Rezayi-zero-modes/en/01.pdf)

  比较粒子数分别为 $`N-kg`$、$`N`$ 和 $`N+kg`$ 的零空间，证明乘上质心波函数后能得到全部零模。给出融合计数成立和低磁通下排除零模的粒子数条件，无标记环面在临界磁通下覆盖全部尺寸。

- 014.02  **[光滑曲面族上的陈特征与电荷泵](preprints/014-Read-Rezayi-zero-modes/曲面族上的陈特征与电荷泵.pdf)**<br>
  [PDF](preprints/014-Read-Rezayi-zero-modes/曲面族上的陈特征与电荷泵.pdf) · [TeX](preprints/014-Read-Rezayi-zero-modes/曲面族上的陈特征与电荷泵.tex) · [Markdown](preprints/014-Read-Rezayi-zero-modes/曲面族上的陈特征与电荷泵.md) · [English PDF](preprints/014-Read-Rezayi-zero-modes/en/02.pdf)

  求出完整零模丛的各阶有理陈特征。对零模等权、对探测扭角平均，单枚基本准空穴沿基本周期无碰撞地正绕一周，绝热泵出 $`+e/(kM+2)`$。

- 014.03  **[从三个第一陈数分离中心荷系数](preprints/014-Read-Rezayi-zero-modes/分离中心荷的紧致曲面例子.pdf)**<br>
  [PDF](preprints/014-Read-Rezayi-zero-modes/分离中心荷的紧致曲面例子.pdf) · [TeX](preprints/014-Read-Rezayi-zero-modes/分离中心荷的紧致曲面例子.tex) · [Markdown](preprints/014-Read-Rezayi-zero-modes/分离中心荷的紧致曲面例子.md) · [English PDF](preprints/014-Read-Rezayi-zero-modes/en/03.pdf)

  在紧致参数曲面上构造亏格六的曲线族，计算费米四体模型在三种磁通下的第一陈数。由此从磁场与曲率的平方项中分离出中心荷系数 $`c=9/5`$。

---

<a name="family-015"></a>

### [015. 费米三体模型过填后的能量代价](preprints/015-Three-body-compression/README.zh-CN.md)

费米 Moore–Read 模型超过最后一个零能粒子数后，最低能量怎样随超额电子数增长？在均匀场、充分大的局部趋平闭曲面上，从多加一个电子到满占据，最低总能量都有线性上下界。由此得到一段化学势区间，其间基态粒子数保持不变。

- 015.01  **[从局部移除电子推导压缩能的线性界](preprints/015-Three-body-compression/费米三体模型过填后的能量.pdf)**<br>
  [PDF](preprints/015-Three-body-compression/费米三体模型过填后的能量.pdf) · [TeX](preprints/015-Three-body-compression/费米三体模型过填后的能量.tex) · [Markdown](preprints/015-Three-body-compression/费米三体模型过填后的能量.md) · [English PDF](preprints/015-Three-body-compression/en/01.pdf)

  利用三体正隙估计中保留的远处接触能，构造每次只移除有界数目的电子的降能操作。对超额电子数 $`k`$，接触与投影模型均满足 $`8\times10^{-12}k\le E_0\le(6+o(1))k`$。

---

<a name="family-016"></a>

### [016. 多体接触模型的临界填充与体压缩能](preprints/016-Contact-interaction-compression/README.zh-CN.md)

在均匀场下，对大环面及磁长尺度上局部趋平的闭曲面，考察 Laughlin 与 Read–Rezayi 模型的过填代价。填充率超过 $`k/(kM+2)`$ 一个固定正数时，每个磁通量子的最低能量都有严格正下界。结论适用于费米子、玻色子及有一致正上下界的单粒子权重。

- 016.01  **[从局部占据限制到多体压缩能下界](preprints/016-Contact-interaction-compression/大环面与闭曲面上的多体压缩能.pdf)**<br>
  [PDF](preprints/016-Contact-interaction-compression/大环面与闭曲面上的多体压缩能.pdf) · [TeX](preprints/016-Contact-interaction-compression/大环面与闭曲面上的多体压缩能.tex) · [Markdown](preprints/016-Contact-interaction-compression/大环面与闭曲面上的多体压缩能.md) · [English PDF](preprints/016-Contact-interaction-compression/en/01.pdf)

  由粒子重合时波函数的消失阶限制局部轨道的占据数，再对圆盘中心取平均。所得不等式同时控制总粒子数和局部密度，给出半径趋于无穷的球内零能态的平均填充上界。

---

<a name="family-017"></a>

### [017. Haffnian 模型的原点低能谱与长波激发](preprints/017-Haffnian-low-energy-spectrum/README.zh-CN.md)

在填充率为 $`1/R`$、最短周期有统一正下界的平坦环面上，Haffnian 的 $`2(t+1)`$ 体变形在基态所在的动量扇区中有一列趋零的正能级。按重数排列，每个固定序号的正能级至多为 $`O(N^{-t})`$。在小非零动量处，亲本和变形模型的最低能量均有二次上界。

- 017.01  **[多体变形在原点动量扇区的正能级](preprints/017-Haffnian-low-energy-spectrum/原点扇区的低能级.pdf)**<br>
  [PDF](preprints/017-Haffnian-low-energy-spectrum/原点扇区的低能级.pdf) · [TeX](preprints/017-Haffnian-low-energy-spectrum/原点扇区的低能级.tex) · [Markdown](preprints/017-Haffnian-low-energy-spectrum/原点扇区的低能级.md) · [English PDF](preprints/017-Haffnian-low-energy-spectrum/en/01.pdf)

  从留数分层中构造与全部零模正交的试探空间。对任意固定的低能门槛，原点扇区内低于该门槛的正能态至少有 $`cN^{t/(t+1)}`$ 个，计入简并度。

- 017.02  **[留数子空间中的能量上下界](preprints/017-Haffnian-low-energy-spectrum/留数子空间的双边比较.pdf)**<br>
  [PDF](preprints/017-Haffnian-low-energy-spectrum/留数子空间的双边比较.pdf) · [TeX](preprints/017-Haffnian-low-energy-spectrum/留数子空间的双边比较.tex) · [Markdown](preprints/017-Haffnian-low-energy-spectrum/留数子空间的双边比较.md) · [English PDF](preprints/017-Haffnian-low-energy-spectrum/en/02.pdf)

  当环面最短周期趋于无穷且两体 Laughlin 参考隙有统一正下界时，在固定的有限留数层内剔除零模后，能量上下界均为 $`N^{-t}`$ 量级。下界仅适用于该试探空间。

- 017.03  **[小非零动量处的激发能二次上界](preprints/017-Haffnian-low-energy-spectrum/小动量二次上界.pdf)**<br>
  [PDF](preprints/017-Haffnian-low-energy-spectrum/小动量二次上界.pdf) · [TeX](preprints/017-Haffnian-low-energy-spectrum/小动量二次上界.tex) · [Markdown](preprints/017-Haffnian-low-energy-spectrum/小动量二次上界.md) · [English PDF](preprints/017-Haffnian-low-energy-spectrum/en/03.pdf)

  直接证明有限环面上 Laughlin 态的导引中心结构因子满足 $`S(k)\ge c\lvert k\rvert^4`$，由单模试探态得到激发能的二次上界。证明无需假设两体 Laughlin 模型有正隙。

---

<a name="family-018"></a>

### [018. Haffnian 模型的低能态数与低温热力学](preprints/018-Haffnian-thermodynamics/README.zh-CN.md)

在填充率为 $`1/R`$、最短周期有统一正下界的平坦环面上，考察 Haffnian 亲本及其多体变形。扣除全部零模后，只要每粒子的能量上限固定为正，窗口内的态数就随粒子数指数增长。由此可得低温自由能的上界和熵的下界。

- 018.01  **[由局部剪切估计正能态数和自由能](preprints/018-Haffnian-thermodynamics/低能态数与低温自由能.pdf)**<br>
  [PDF](preprints/018-Haffnian-thermodynamics/低能态数与低温自由能.pdf) · [TeX](preprints/018-Haffnian-thermodynamics/低能态数与低温自由能.tex) · [Markdown](preprints/018-Haffnian-thermodynamics/低能态数与低温自由能.md) · [English PDF](preprints/018-Haffnian-thermodynamics/en/01.pdf)

  用粒子对测量检测局部弱剪切。当 $`C/N\le E\le c_0N`$ 时，$`(0,E]`$ 内态数的对数至少为 $`c\sqrt{NE}`$。相应低温区内有 $`F_N/N\le-c'T^2`$ 和 $`S_N/N\ge c'T`$。

---

<a name="family-019"></a>

### [019. 分数量子霍尔基态的实空间纠缠面积律](preprints/019-Quantum-Hall-area-laws/README.zh-CN.md)

对 Laughlin、Moore–Read、一般 Read–Rezayi 和 Haffnian 模型的致密零能态，球冠和环面圆盘的实空间纠缠熵都与边界长度同阶。结论还适用于按比例放大的一类分片光滑区域，允许角点、孔洞和环面上不可收缩的边界。证明无需假设谱隙。

- 019.01  **[球冠纠缠熵的上下界](preprints/019-Quantum-Hall-area-laws/球冠纠缠的微观双边界.pdf)**<br>
  [PDF](preprints/019-Quantum-Hall-area-laws/球冠纠缠的微观双边界.pdf) · [TeX](preprints/019-Quantum-Hall-area-laws/球冠纠缠的微观双边界.tex) · [Markdown](preprints/019-Quantum-Hall-area-laws/球冠纠缠的微观双边界.md) · [English PDF](preprints/019-Quantum-Hall-area-laws/en/01.pdf)

  粒子碰撞时的零点限制了球冠内可用的多项式维数，跨越边界的局部纠缠则给出熵的下界。两界对球冠纬度一致，保留球极附近连续轨道时也有相应的上界。

- 019.02  **[环面上任意纯基态的圆盘纠缠](preprints/019-Quantum-Hall-area-laws/环面圆盘的面积律.pdf)**<br>
  [PDF](preprints/019-Quantum-Hall-area-laws/环面圆盘的面积律.pdf) · [TeX](preprints/019-Quantum-Hall-area-laws/环面圆盘的面积律.tex) · [Markdown](preprints/019-Quantum-Hall-area-laws/环面圆盘的面积律.md) · [English PDF](preprints/019-Quantum-Hall-area-laws/en/02.pdf)

  利用整个零空间共有的磁平移周期控制粒子密度。只要圆盘直径足够大且不超过环面最短周期，熵与周长同阶，结论允许不同动量零模的任意纯态叠加。

- 019.03  **[带角点、孔洞和非收缩边界的切口](preprints/019-Quantum-Hall-area-laws/一般切口的面积律.pdf)**<br>
  [PDF](preprints/019-Quantum-Hall-area-laws/一般切口的面积律.pdf) · [TeX](preprints/019-Quantum-Hall-area-laws/一般切口的面积律.tex) · [Markdown](preprints/019-Quantum-Hall-area-laws/一般切口的面积律.md) · [English PDF](preprints/019-Quantum-Hall-area-laws/en/03.pdf)

  通过圆盘平均与局部平移，证明固定的 Lipschitz 区域按比例放大时，若边界分片 $`C^{1,\alpha}`$，则熵与周长同阶。满足嵌入条件的平面凸体另有与形状无关的周长上界。

---

<a name="family-020"></a>

### [020. 有限排斥强度下的分数量子霍尔残余熵](preprints/020-Quantum-Hall-residual-entropy/README.zh-CN.md)

在局部趋于平面的闭曲面上，考察能量密度趋零的混态。致密填充时，Read–Rezayi 系列和 Haffnian 模型的每磁通熵均趋于零，包括无隙情形。对低于致密填充的 Laughlin 模型，计入次广延能窗内的全部正能态后，零温熵密度仍由精确零模数决定。

- 020.01  **[致密填充下的低能态计数与熵密度](preprints/020-Quantum-Hall-residual-entropy/次广延能窗与零温熵密度.pdf)**<br>
  [PDF](preprints/020-Quantum-Hall-residual-entropy/次广延能窗与零温熵密度.pdf) · [TeX](preprints/020-Quantum-Hall-residual-entropy/次广延能窗与零温熵密度.tex) · [Markdown](preprints/020-Quantum-Hall-residual-entropy/次广延能窗与零温熵密度.md) · [English PDF](preprints/020-Quantum-Hall-residual-entropy/en/01.pdf)

  用相互重叠的局部轨道窗口估计全系统的熵。在致密填充下，若磁通为 $`L`$，能量上限为 $`o(L)`$，则窗口内的态数至多次指数增长，无需假设每个尺寸都存在零模。

- 020.02  **[有限强度 Laughlin 模型的零温熵曲线](preprints/020-Quantum-Hall-residual-entropy/有限硬核的完整零温熵曲线.pdf)**<br>
  [PDF](preprints/020-Quantum-Hall-residual-entropy/有限硬核的完整零温熵曲线.pdf) · [TeX](preprints/020-Quantum-Hall-residual-entropy/有限硬核的完整零温熵曲线.tex) · [Markdown](preprints/020-Quantum-Hall-residual-entropy/有限硬核的完整零温熵曲线.md) · [English PDF](preprints/020-Quantum-Hall-residual-entropy/en/02.pdf)

  对 $`m\ge2`$ 和 $`0<\nu<1/m`$，零模计数、次广延能窗计数与任意降温速率下的正则系综给出同一条熵密度曲线。达到熵上界的低能态不会出现大尺度密度分离。

---

<a name="family-021"></a>

### [021. 费米 Laughlin 与 Moore–Read 模型的低温激活](preprints/021-Quantum-Hall-activation/README.zh-CN.md)

对球面上的费米 Laughlin $`V_1`$ 模型及球面和大环面上的费米 Moore–Read 模型，在存在零模且填充率有正下界的固定粒子数扇区，估计正能态数与零模数之比。每磁通内能及扣除零模贡献后的每磁通熵在低温下都有指数型上下界，尚未确定唯一的激活能。

- 021.01  **[严格正能态的计数与低温激活界](preprints/021-Quantum-Hall-activation/严格正能态数与低温激活.pdf)**<br>
  [PDF](preprints/021-Quantum-Hall-activation/严格正能态数与低温激活.pdf) · [TeX](preprints/021-Quantum-Hall-activation/严格正能态数与低温激活.tex) · [Markdown](preprints/021-Quantum-Hall-activation/严格正能态数与低温激活.md) · [English PDF](preprints/021-Quantum-Hall-activation/en/01.pdf)

  用局部降能估计求上界，构造稀疏激发求下界。当 $`E_*\le E\le e_*L`$ 时，$`(0,E]`$ 内态数与零模数之比的对数与 $`E\log(L/E)`$ 同阶，其中 $`L`$ 为磁通。

---

<a name="qcd"></a>

## 微扰量子色动力学

<a name="family-022"></a>

### [022. 电子正电子湮没的能量关联](preprints/EEC-NNLO/README.zh-CN.md)

在无质量矢量流 QCD 中，研究能量关联随夹角 $`\chi`$ 的变化。令 $`z=(1-\cos\chi)/2`$。NNLO 的小角展开已算到 $`z^1`$，包含七种颜色结构。更高阶的逐幂对数上界在领先颜色下已推广到任意阶，完整颜色下仍有未决情形。

- 022.01  **[NNLO 能量关联的端点分布与全角级数](preprints/EEC-NNLO/report_v20.pdf)**<br>
  [PDF](preprints/EEC-NNLO/report_v20.pdf) · [TeX](preprints/EEC-NNLO/report_v20.tex) · [Markdown](preprints/EEC-NNLO/source/eec_nnlo/report_v20.md) · [English PDF](preprints/EEC-NNLO/en/01.pdf)

  给出两端的奇异分布、小角首个幂修正的七色结果和开角区间的收敛级数。报告区分解析表示和实际求值，并保留 C 参数矩尚未解释的数值差额。

- 022.02  **[小角展开第二个幂修正的七色系数](preprints/EEC-NNLO/v22rjoin.pdf)**<br>
  [PDF](preprints/EEC-NNLO/v22rjoin.pdf) · [TeX](preprints/EEC-NNLO/v22rjoin.tex) · [Markdown](preprints/EEC-NNLO/source/eec_nnlo/derivations/v22rjoin.md) · [English PDF](preprints/EEC-NNLO/en/02.pdf)

  在 Born 归一、$`\mu=Q`$ 的约定下，合并实辐射和虚修正，给出 $`z\ln^j z`$ 在 $`j=0,1,2`$ 时的全部 21 个系数。复算脚本同时检验极点与更高次对数的消去。

- 022.03  **[从四阶到任意阶的小角对数](preprints/EEC-NNLO/post_nnlo.pdf)**<br>
  [PDF](preprints/EEC-NNLO/post_nnlo.pdf) · [TeX](preprints/EEC-NNLO/post_nnlo.tex) · [Markdown](preprints/EEC-NNLO/source/eec_n3lo_logs/README.md) · [English PDF](preprints/EEC-NNLO/en/03.pdf)

  对固定角幂研究微扰第 $`k`$ 阶的对数次数。领先颜色下的上界为 $`k-1`$，非单态最高味数项达到这一界。完整颜色的四、五阶满足该界，六阶降到五次仍有条件。

---

## 未完成稿

[配对态的零温熵](drafts/Paired-state-entropy/)还缺少证明上界所需的取样估计，未计入上表。
