# 初级线的一圈四体有限干涉

取 \(q_1\bar q_2 Q_3\bar Q_4\)，电流在 12 线上，\(S=s_{12},u=s_{34}\)，\(0<S,u,\sqrt S+\sqrt u<1\) 的内部相点。定义 \(B\) 为 [abrr_checks.born](../src/abrr_checks.py) 的原始四体自旋和，即树图去除耦合与颜色后的 \(-g_{\mu\nu}\) 收缩，无 Born 迹除数。在两条线上各扣除一个完整的时间样夸克形状因子。以 \(a C_F\) 为单位并包含两倍实部，任一条虚度 \(v\) 的形状因子为
\[
 F_q(v)=v^{-\epsilon} e^{\gamma_E\epsilon}
 \frac{\Gamma(1+\epsilon)\Gamma^2(1-\epsilon)}{\Gamma(1-2\epsilon)}
 \cos(\pi\epsilon)\frac{-(2-\epsilon+2\epsilon^2)}{\epsilon^2(1-2\epsilon)}.
\]
推导见[次级谱函数](abvp.md)。下文计算 \(\mathcal H\)，使四体直接项的 \(C_F^2 f\) 虚干涉在交换对称后为
\[
 [F_q(S)+F_q(u)] B_D+\mathcal H+O(\epsilon).
\]
这里 \(B_D\) 保留 \(D\) 维，只有括号之外的局部有限余项可取四维。另有不同拓扑的实虚贡献，包括初级线上虚泡和同味交换干涉乘虚泡，此处没有包含它们。

## 1. 由 BDK 的色序原始振幅得到 \(\mathcal H\)

使用 [Bern、Dixon、Kosower hep-ph/9708239v1](https://arxiv.org/pdf/hep-ph/9708239v1) 第 8–9、13 页式 (2.10)、(2.11)、(2.15)、(2.16)。对同一电磁流，树颜色为 \(c_1-c_2/N_c\)，其中 \(c_1,c_2\) 分别是交叉、直连的两个 Kronecker 张量。树投影与 \(c_2\) 正交，所以只需 \(N_c A_{6;1}\)。第一种螺旋度的相关项为
\[
 N_c A^{++}(1,2,3,4)+\frac1{N_c}
 [-2A^{++}(1,2,3,4)-2A^{+-}(1,3,2,4)+A^{\rm sl}(2,3,1,4)].
\]
这里的腿序使用原文编号 \((q,\bar Q,Q,\bar q)\)。另一螺旋度交换 \(++,+-\)，并把最后一项改为 \(-A^{\rm sl}(3,2,1,4)\)。两种树振幅在颠倒次级腿并对应切换螺旋度时反号。故 \(1/N_c\) 括号中前两项的干涉在次级交换对称后消失，物理上是两条线间的 Abelian 箱图与树干涉为奇。不同电流位置的干涉没有这一结论。取 \(1/N_c=C_A-2 C_F\)，两种螺旋度剩下的 \(C_F\) 项相对各自的树振幅都给 \(+2A^{\rm sl}/A^{\rm tree,sl}\)。

原文第 38–39 页式 (6.1)、(6.5)，第 65–66 页式 (12.9)–(12.13) 给出树及单圈。以 \(T=A^{\rm tree,sl}/i\)，去掉 \(i c_\Gamma\) 后单圈为 \(T V^{\rm sl}+F^{\rm sl}\)。因 \(g_s^2 c_\Gamma\) 在四维为 \(a/2\)，取两倍实部后极点与尺度对数来自 \(2V^{\rm sl}\)。常数为 \(2(-4-7/2)=-15\)。FDH 到 HV 的附加系数 \(-N_c(2/3-1/N_c^2)=C_A/3-2C_F\) 在此另给 \(-2\)。耦合制转换的纯 \(C_A\) 项不影响本结果。两条完整形状因子共含 \(-16\) 常数，故扣除后余下 \(-1\)。HV 到 CDR 所需的树级维数效应已在 \(B_D\) 中保留，普适 Gamma 因子与时间样相位随形状因子一同扣去。

于是
\[
 B=8\sum |T|^2,\qquad
 \boxed{\mathcal H=8\sum\big[2\operatorname{Re}(T^*F^{\rm sl})-|T|^2\big].}
\]
求和包含次级线两种螺旋度选择，以及初态轻子沿 \(\pm x,\pm y,\pm z\) 的六个方向。轻子张量在这些方向上的反对称部分消失，对称部分平均为各向同性。因张量在方向上至多二次，这一离散投影是精确的。以第一式逐点对照独立 Dirac 迹固定方向和的归一化，不引入对物理 EEC 的拟合。

[abrr_virt.py](../src/abrr_virt.py) 的 remainder(p) 输入 \(n\times4\times4\)，顺序为 \(q,\bar q,Q,\bar Q\)，四向量能量在首项。它读取 [MCFM 10.3.1](https://mcfm.fnal.gov/downloads/MCFM-10.3.1.tar.gz) 的 Wbb/fsl.f，核验 SHA-256 后将算术表达式转成 NumPy，复用 [singlet_rv.py](../src/singlet_rv.py) 的 spinor、\(L_0,L_1\)、三质量三角及双质量盒函数。三角 \(I_3\) 对腿置换对称，在衰变支始终将最大不变量 \(Q^2\) 置于最后。直接沿用 fsl.f 中第二次调用的参数顺序而不换支，可能使实对数参数为负。该实现以 IEEE 双精度计算，深近奇异的 Gram 行列式消去仍可能丢失精度。

## 2. 另一套四体结果与局域匹配

[固定版本 EERAD3](https://gitlab.com/eerad-team/releases/-/tree/36ebb48299a6f8299d7eb9ccdc3a9b4ac7d1efe9) 的 src/Zqq/virtZQ.f 第 1318–1335、34360–35027 行，sigZQ.f 第 572–617 行，src/core/ants.f 第 921–955 行给出第二套直接标量不变量算法。用原始函数值 \(U_a={\tt ua12}\)，\(U_b={\tt ub12}\)。标号 \(12,21\) 仅交换初级两条腿。在 \(3\leftrightarrow4\) 交换下 \(U_a\) 为奇，\(U_b\) 为偶。EERAD3 的 \(B_4^0=B/16\)，包装函数值是原始值除以 8。将程序约定中除去极点后的 \(3\ln(u/S)\) 项与两个完整形状因子差合并，得到
\[
 \boxed{\mathcal H=U_b(12)+U_b(21)+(16+3\ln(u/S))B.}
\]
代回 [nsref_kernel.py](../src/nsref_kernel.py) 中 \(C_F^2 f\) 投影的相关部分，有
\[
 \left\langle[19+3\ln(u/S)]B_4^0+
 \frac12\sum_{12,21}\frac{2U_a+U_b}{8}\right\rangle_{3\leftrightarrow4}
 =\frac{\mathcal H+3B}{16}.
\]
这里的 3 是两条线各自的积分实天线加形状因子留下的 \(3/2\) 之和。因此固定 \(u>0\) 的初级线只加 \((\mathcal H+3B/2)/16\)，次级线的另一份已在次级核内。以四维无量纲相空间 \(d\widehat\Phi_4\) 定义 \(d\Phi_4/\Phi_2(1)=(1/16\pi^2)^2d\widehat\Phi_4\)，因子 \(1/16\) 来自 \((8\pi^2)^2\) 和两体 Born 迹 \(4\)。[primary_sub.py](../src/primary_sub.py) 中 hard 与 local 分别用 \(\mathcal H/16\) 及 \(3B/32\)，其余为五体 \(P\) 实切与映射树的局域差。不能把这一等式当成所有天线反项之和，尤其不能省略 \(q\bar qgg\) 与同味交换项。

## 3. 极限与独立验证

[abrr_virt_check.py](../src/abrr_virt_check.py) 编译 EERAD3 的 setup 和两种标量余项，并与 BDK 结果在相同四体点逐点比较。[机器结果](../results/abrr_virt.json) 中 16 点的最大偏差除以 \(B\) 为 \(3.89\times10^{-13}\)，\(U_a\) 交换残量和 \(U_b\) 交换残量分别小于 \(2.49\times10^{-14},1.38\times10^{-13}\)。树与 Dirac 迹的最大相对差为 \(1.78\times10^{-15}\)。改变轻子正交基和交换初级两腿的最大变动除以 \(B\) 为 \(1.86\times10^{-13},7.72\times10^{-14}\)。

* 软 \(K\) 检验把次级两腿同时缩放再整体 boost 和恢复 \(Q=1\)。在 \(10^{-5},10^{-6},10^{-7}\) 时 \(\mathcal H/B\) 分别约为 \(-2.99\times10^{-3},-3.64\times10^{-4},-4.30\times10^{-5}\)，趋向电磁软定理给出的零。
* 对 \(u\to0\)，取 \(S\) 和 \(q\) 在初级对静止系中的极角固定。用三条正交的次级静止系单位向量精确平均二次衰变张量。极限为 \(2\widetilde A_3^1/T\)，\(T=[(S+x)^2+(S+y)^2]/(xy)\)，\(x=s_{1K},y=s_{2K}\) 在无质量极限取值。参照 EERAD3 的 src/core/ants.f 第 579–620 行，保持其中完整的 \(-3\ln S\) 修正。三个不同三体点降至 \(u=10^{-11}\) 后的最大绝对差为 \(6.23\times10^{-9}\)。此处维数极点已在固定 \(u\) 下消去。逼近该极限并不能替代 \(u\) 积分与零虚度反项的匹配。

## 4. 退化 Gram 行列式与高精度复查

[abrr_virt_mp.py](../src/abrr_virt_mp.py) 保留相同的 fsl 算术式，改用 mpmath 独立实现特殊函数、旋量和相空间。输入由上述 \(S,u\) 和[初级匹配](primary_sub.md)的 \(\cos\theta,\mu,\varphi\) 定义。phase 和 amplitude 接受高精度相空间和四体矩阵。stable_remainder 接受一般方向的双精度事件，检测 \((|\mathbf K|/E)^2<10^{-5}\) 或 \(1-|\cos\theta|<10^{-6}\) 及非有限值。命中时，先重建满足质量壳与动量守恒的内部点，再以 68 位重算。这个经验阈值用于预警，不能保证整个相空间的精度，精确端点不在此函数定义域。

[浮点压力测试](../results/abrr_virt_mp.json)固定 \(\mu=0.47,\varphi=0.77\)。令 \(u=0.09,\ S=(1-\sqrt{u})^2-h,\ \cos\theta=0.24\)，则 \(h=10^{-9}\) 和 \(10^{-12}\) 时 \(\mathcal H/B\) 的双精度误差已达 \(14.72\) 和 \(1.47\times10^7\)，而 95 位结果趋于 \(-2.751646158\)。另测 \(S=0.28,\ u=0.09,\ \cos\theta=1-h\)，和 \(S=0.28,\cos\theta=0.24,u=h\)。三类共 12 点，55、95 位结果的最大绝对差低于 \(6.7\times10^{-34}\)。因两套计算共享原始振幅表达式，这里仅检验浮点稳定性。

[数字网格复查](../results/abrr_virt_audit.json)按主计算的原始随机化种子重建四体相点，分别对 primary_ss、primary_ss_reduce 和 primary_sub_mc 中命中上述条件的 9、15、2 个虚图值改用 68 位计算。按每个角点原始权重累加改变量的绝对值，三组中分别至多 \(2.25\times10^{-11},4.19\times10^{-12},3.11\times10^{-12}\)。未改写主计算表，此检验不覆盖未命中点、五体实图消去或 Monte Carlo 漏采样。复算需先生成三组结果，再执行

~~~bash
OPENBLAS_NUM_THREADS=1 python src/abrr_virt_mp.py
OPENBLAS_NUM_THREADS=1 python src/abrr_virt_mp.py --audit
~~~
