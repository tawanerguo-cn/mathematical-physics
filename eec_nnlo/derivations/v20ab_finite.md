# \(C_F^2 T_F n_f\) 的全质量积分与有限部

[球面解](v20ab.md)处理全部初级线五体测量，[条件级数](v20ab_series.md)进一步积掉一项能量。这里给出完整开角颜色有限部的求值方法。所有数值积分都覆盖完整物理区间。尚未求出全部外积分的闭式或严格数值精度界。

## 一、整体 K 的质量减项

沿用 [CDR 谱匹配](primary_match.md)和[零质量边界](primary_convergence3.md)。以 \(\mathcal L\) 表示三体角投影，\(A_0=\mathcal L[T]\)，\(S_3\) 表示三体夸克对质量平方。令
\[
 b_f=\frac23,\qquad
 I(t)=\frac{t^3}3+\frac32t^2+(5-\pi^2/3)t,\qquad
 C_M=6\zeta_3+\frac{\pi^2}2-\frac{19}2 ,
\]
\[
 P(l)=b_f\{ F_0+\mathcal L[T I'(l-\ln S_3)]\}.
\]
\(C_M\) 是[质量天线原函数](../src/primary_slice.py)在 \(u=1\) 的值。该函数在零点为 \(I(\ln u)+O(u\ln^2u)\)。于是
\[
\boxed{\begin{aligned}
 R(z)&=\int_0^1\frac{du}{u}
 \left[u(D_{\rm PP}+D_{\rm PS})-P(\ln u)\right]+\Delta_M ,\\
 \Delta_M&=b_f\left(\mathcal L[T I(-\ln S_3)]-C_M A_0\right).
\end{aligned}}
\]
先把 u 下限取为正数 \(\eta\)。对每个 \(S_3>\eta\) 取 \(m=u/S_3\)，有
\(\int_\eta^1\mathcal M(u)\,du/u=
\mathcal L[T\{C_M-I(\ln\eta-\ln S_3)\}]+o(1)\)。
在固定内角，三体投影后的端区权是可积整数幂乘对数。\(S_3<\sqrt\eta\) 区域的对数矩随 \(\eta\to0\) 消失，外部的尾项按原函数的零点余量控制。两边减掉同一 \(P\) 的原函数即得上式。用[实现](../src/v20ab_full.py)和原有有限截断 primary_slice.counter 独立检查，取 \(\eta=10^{-12}\)，四角最大绝对差小于 \(7.4\times10^{-7}\)。

三个多项式系数来自无质量匹配，未用整色数值拟合。实算取 \(u=s^2,\ s\in(0,1)\) 作 Gauss–Legendre 求积。另按[逐十倍虚度](../src/v20ab_R.py)分段核对。以 \(z=1/2\) 的[细网格](../results/v20ab_R_0.5_L2_8.json)为例，在 \(u\) 的前五段 \((10^{-1},1),\ldots,(10^{-5},10^{-4})\)，R 依次贡献 6.480608、3.242496、0.830613、0.182739、0.034782。前两段和 v2 的 \(6.480806\pm0.000298,3.2574\pm0.0514\) 相容。\(u<10^{-7}\) 时减前各项比减后余量大许多，固定网格最后一段在不同分辨率出现符号变化。整段结果没有使用任何尾部拟合。

### \(\Delta_M\) 的全角解析解

记 \(G(j)=\mathcal L[T S_3^j]\)。沿用[三体角投影](primary_series3.md)的六项 Gauss 函数并把正整数 j 换为零点附近的复变量。积分在 \(|j|\le 1/4\) 由 Euler 权支配。直接求导得到
\[
 \Delta_M=b_f\{-G'''(0)/3+3G''(0)/2-(5-\pi^2/3)G'(0)-C_M G(0)\}.
\]
每项为 \(E(a,b,c)=\frac12(1-z)^b z^c {\rm B}(h,k)\,{}_2F_1(h,h;h+k;z)\)，\(h=3+b+c,\ k=3+a+c\)。取 \(\rho=1/4\)，以 \(v_\pm=v(0)\pm\rho v'(0)\) 界定每项实仿射参数。绝对值上界的首项是 \((1-z)^{b_-}z^{c_-}{\rm B}(h_-,k_-)/2\)，逐项乘
\[
 z\frac{(h_++n)^2}{(n+1)(h_-+k_-+n)}.
\]
第 N 项以后用统一上界 \(z[1+(h_+-1)/(N+1)]^2\)，一旦小于一即可用几何尾。i 阶导数的界再乘 \(i!/\rho^i\)。[程序](../src/v20ab_offset.py)用四项 Arb 幂级数和这一尾界，给出[九角解析值](../results/v20ab_offset.json)。整段数值计算中的三体 Gauss–Legendre 版本与此项的最大差为 \(9.81\times10^{-13}\) 以内。这个尾界只用于 \(\Delta_M\)。

## 二、剩余相空间

PP、PG 用[反冲变量](v20ab.md)并取
\[
 H=-\ln u,\quad p=-\ln(1-x),\quad q=-\ln(1-r),\quad
 0<p<H,\quad0<q<H-p .
\]
两层都用 \(t^2(3-2t)\) 平缓端点对数。对 \(1-x\simeq u,\ y\) 极小的相点，D3 与 D4 接近重合。首轮长双精度在 \(x=0.999998273,\ y=7.79\,10^{-17}, z=1/2,\ r=2.1197\,10^{-5}\) 等几何出现非有限量。现按正量乘积求 y，所有 PP 的非有限点和 \(y<10^{-15}\) 的点均在 110 位 Arb 重新算同一积分核。没有删除事件。

PS 以 \(E=K^0=\sqrt u\cosh\eta,\ k=|\boldsymbol K|=\sqrt u\sinh\eta,\ S=1-2E+u\)，\(0<\eta<-\ln(u)/2\)。标定初级腿的能量分数 \(X=2a^0\) 范围为 \(1-E\pm k\)。次级圆周测量中的
\[
 h=\frac{X-S}{2EX},\quad R_c^2=(h-z)^2+u z(1-z)/E^2
\]
在低质量下产生窄峰。以 \(f=1-2Ez,\ d=2\sqrt{u z(1-z)}\) 配方，取
\[
 X=\frac{S(f+d\sinh t)}{f^2+d^2}.
\]
两个实端点按 \(\operatorname{asinh}\) 反解。相空间 \(2k\,dS\,dc/2\) 的绝对测度为 \(2k\,d\eta\,dX\)。由[圆周张量](primary_fixed.md)直接消去次级方向。SS 用[次级对能量变量](primary_ss.md)，原双方位积分替换为球面解的 \(T_{\rm SS}\)。SS 在零质量端已有额外 u 因子。

## 三、有限虚图和整色

用 v3 的分配，取四体余项 \(\mathcal H\) 为 [BDK 干涉](abrr_virt.md)减两个形状因子。\(H_i(u,z)\) 是这些余项以每单位 \(du\,dz\) 投影，已经除以 16。PP 的 \(y=(1-x-u)/(1-zx)\)，\(0<x<1-u\)，用 primary_h.projected 两方向平均，权为 \(x^2 y^2/[2(1-zx)]\)。PS 使用本页的 X 变换并保留映射后的完整三维极化矩阵。SS 取次级二体方位的两点平均。令
\[
 H_{\rm int}=\int_0^1\frac{du}{u}\left[u(H_{\rm PP}+H_{\rm PS})-b_f H_0\right].
\]
用 [v3 解析基项](primary_series3.md)的 \(\mathcal C_*=V-2X_{\rm exch}+3 B_f/2+D_3-10(F_0+H_0)/9\) 后，
\[
 \boxed{C_{FFf}=\mathcal C_*+R+H_{\rm int}+\int_0^1du(D_{\rm SS}+H_{\rm SS}) .}
\]
\(3B_f/2\) 已包括 SS。一般尺度再加 \((-A_0-4B_{FF}/3)\ln(\mu^2/Q^2)\)。所有项都按 Born 归一，三色五味只对该颜色贡献乘 \(40/9\)。

[任意开角求值器](../src/v20ab_point.py)直接调用上式。默认按 primary_fixed.pol4 的阈值对 Gram 退化启用多精度，较慢。参数 --quick 用同一 4 个极化方向及双精度 BDK，不对 Gram 退化作逐点多精度恢复，非有限结果会报错。九角[批量装配](../src/v20ab_join.py)用快速虚图算法，重用各自的 R 归档与 v3 解析基项。v2 的数值补项只参与误差比较。[另表](../results/v20ab_table.json)只换掉 R，保留 v2 的其它项。名为 full_L 的原始文件是 R 的逐节点记录，其中 full_with_v2_others 也仅供比较。最终全确定性结果见[开角表](../results/v20ab_open.csv)。

## 四、数值校验的范围

- [PP 与 PG 的局部比较](../results/v20ab_recoil_check.json)在 6 组不同排序和几何中，将球面结果 \((J,C)\) 换回 \(D=4-2\epsilon\) 的两项 \((-J,C+2J+2\partial_DJ)\)，与独立方位平均及分段极角求积比较，最大缩放差 \(7.48\times10^{-15}\) 以内。两路径共享原发射张量。
- 在 \(u=0.075\) 的九角检验，PP、PG 减初级天线后的单极绝对值均低于 \(2.36\times10^{-13}\)，有限值对原实事件抽样的最大偏差为 1.23 个原标准误。PS、GS 的最大偏差为 3.37 个原标准误，出现在 \(z=0.95\)。[逐角记录](../results/v20ab_table.json)保留这一张力。独立重做 16 组各 \(2^{16}\) 点的[原始实事件抽样](../results/v20ab_ps_check.json)，得 \(-0.95607\pm0.00303\)，与 60 阶球面积分 \(-0.958649\) 相差 0.85 个新标准误。未按此差值修正结果。
- [全质量开角表](../results/v20ab_open.csv)中 L0、L1、L2 分别在 \(s=\sqrt u\) 取 20、32、44 个节点，PP 二重积分每轴取 24、32、44 个节点，SS 每轴取 10、14、18 个节点。PS 网格按 \(-\ln u\) 增加，具体阶数见[求值代码](../src/v20ab_R.py)。L2 仅 PP 与 PG 的球面积分用四倍精度，其余沿用长双精度或双精度。各列是三套离散近似，未作拟合。
- 在 \(z=0.5\) 三套结果为 \(-6.93141,-6.91392,-6.90995\)。在 \(z=0.99\) 为 \(38318.45,38309.43,38305.53\)。在 \(z=0.01\)，L0 到 L1 与 L1 到 L2 的改变量反号，且没有明显减小。不能从最后两个网格的差严格推断真实误差。v2 比对共用匹配和部分振幅，没有独立外部的同色逐点数据。

下表保留足够数字让读者看清网格差。L2 是本轮较细的整色数值。前三列全部独立于 v2 蒙特卡洛均值。

| \(z\) | L0 | L1 | L2 | v2 抽样 |
|---|---:|---:|---:|---:|
|0.01|8245.023|8245.363|8244.997|\(10866\pm2576\)|
|0.05|931.251|931.255|931.229|\(929.4\pm8.2\)|
|0.10|333.135|333.091|333.088|\(342.8\pm10.2\)|
|0.25|64.02669|64.02922|64.02868|\(64.52\pm0.69\)|
|0.50|−6.93141|−6.91392|−6.90995|\(-7.08\pm0.44\)|
|0.75|−37.62897|−37.59073|−37.57599|\(-36.90\pm0.51\)|
|0.90|125.507|125.717|125.795|\(127.7\pm2.8\)|
|0.95|1184.035|1184.180|1184.413|\(1199.9\pm14.7\)|
|0.99|38318.45|38309.43|38305.53|\(38141\pm205\)|

另有 v2 的成对方位复算，在 \(z=0.01,0.1,0.5\) 依次为 \(8313\pm66,\ 331.94\pm1.51,\ -6.79\pm0.25\)。两份抽样并非两套独立振幅。

## 五、复算

在项目根目录取 PYTHONPATH 含 build/lib 与 src，OPENBLAS_NUM_THREADS=1。Windows 的两个目录用分号分隔。需要 Python 3.12、NumPy、SciPy、mpmath、python-flint 和支持 quadmath 的 g++。构建产物可在 build/v20ab 重建。

~~~sh
python src/v20ab_build.py --long 1
python src/v20ab_build.py
python src/v20ab_build.py --pp --long 1
python src/v20ab_build.py --pp 1
python tests/v20ab_sphere_check.py
python tests/v20ab_recoil_check.py
python tests/v20ab_ps_check.py
python src/v20ab_series.py
python src/v20ab_ppseries.py
python src/v20ab_offset.py
python src/v20ab_grid.py 16 24 36
python src/v20ab_pp.py 16 24 32 48
python src/v20ab_R.py .5 2 8 8
python src/v20ab_full.py 0 20
python src/v20ab_full.py 1 32
python src/v20ab_full.py 2 44 --quadPP
python src/v20ab_table.py
python src/v20ab_join.py 0 1 2
python src/v20ab_release.py
python src/v20ab_point.py .5 1 28 16 --quick
python src/v20ab_point.py .5 1 28 16
python tests/v20ab_finite_check.py
python src/v20ab_point.py .37 0 20 12 --quick
~~~

分段、全域及批量装配脚本默认续算同名记录。要从头核验这些网格，使用不带相应 v20ab_R、v20ab_full 和 v20ab_join 结果的独立工程副本。v20ab_point.py 每次直接执行剩余积分。半角的同一 28 点质量网格下，Gram 退化启用多精度与快速虚图结果相差 \(1.2\times10^{-13}\) 以内，见[验证记录](../results/v20ab_validation.json)。另选九角表中不存在的 \(z=0.37\) 验证此路径，16 点质量网格与 20 点质量网格分别得 18.3282 和 18.3199。两次 SS 网格也不同，不能以其差界定单一来源的误差。
