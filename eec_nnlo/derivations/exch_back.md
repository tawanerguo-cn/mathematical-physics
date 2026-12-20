# 同味交换单泡的背对背 leading power

沿用 [交换项](exch.md) 的归一化和 [小角推导](exch_small.md) 的三共线变量，\(\mu=Q\)。令 \(\eta=1-z\)，在开区间有
\[
 \boxed{\eta C_{\rm X}(z)=\frac43 b_1\ln\eta+c_1+o(1)},\qquad
 b_1=-\frac{13}8-\zeta_3+\frac{\pi^2}4,
\]
\[
 \boxed{c_1=-\frac{29}{540}\pi^4-\frac{23}9\zeta_3
           +\frac{647}{216}+\frac{205}{324}\pi^2}
 =0.936875316097321113074153297715\ldots .
\]
一般尺度时 \(c_1\to c_1-4b_1 L/3\)。数字剥去了 \(C_F(C_A-2C_F)T_F n_f\)。这里只取物理天线排序，结论不包含端点接触项。

## 1. 测量与 Mellin 投影

\(\tau=s_{234}\) 是同时产生小角与背对背极点的三共线尺度。对硬腿 1 与三条子腿的配对，精确有
\[
 z_{1i}=\frac{y_i}{x_i},\qquad
 1-z_{1i}=\frac{\tau R_i}{x_i},\qquad
 (R_2,R_3,R_4)=(v-J,w-E,u-D).
\]
其中 \((y_2,y_3,y_4)=(A,B,C)\)，\(u=1-C,v=1-A,w=1-B\)。取矩 \(\int_0^1 dz\,z(1-z)^\nu C_{\rm X}(z)\)，其余三对在 \(\tau\to0\) 时受 \(z\) 因子抑制。归一化和极点提取与小角相同，但三个配对权重为 \(y_i\)，和为 1。定义
\[
 p_1=\langle H\rangle,\qquad
 j_1=\left\langle H\left[\ln(DJ)+2\sum_{i=2}^4 y_i\ln\frac{y_i}{R_i}\right]\right\rangle .
\]
则
\[
 \int_0^1 dz\,z(1-z)^\nu C_{\rm X}(z)=
 -\frac13\left[-\frac{2p_1}{\nu^2}+\frac{j_1-10p_1/3}{\nu}\right]+O(1).
\]
因此 \(b_1=-p_1/2\)，\(c_1=-(j_1-10p_1/3)/3\)。

## 2. 两个额外的内角对数

记 \(K_D=\langle H\ln(u-D)\rangle_\Omega\)，\(K_E=\langle H\ln(w-E)\rangle_\Omega\)。两者都可以复用小角方位平均，分别以 \(t=D/u,E/w\) 为极角，只将 \(\ln t\) 换为 \(\ln(1-t)\)。利用
\[
 \int_0^1\operatorname{sgn}(t-a)\ln(1-t)dt=-1+2a+2(1-a)\ln(1-a),
\]
得到
\[
 K_D=(\ln u-1)H_0-2k\ln Z-\frac{2u}v(1-Z)\ln(1-Z)
      +2k[\operatorname{Li}_2(Z)-\zeta_2].
\]
对 \(K_E\) 的一个分支，\(s=1-C/(wv)=AB/(wv)\)。用 \(a=w/B\) 有
\[
 w\int_0^1\frac{\operatorname{sgn}(t-1+s)\ln(1-t)}{1-wt}dt
 =2[\ln s\ln(1+as)+\operatorname{Li}_2(-as)]-\operatorname{Li}_2(-a).
\]
因为 \(as=A/v\)，可用 \(\operatorname{Li}_2(-A/v)=-\operatorname{Li}_2(A)-\ln^2 v/2\) 以及 \(w,B\) 的同类恒等式。最终 \(K_E=U(v)+U(u)\)，其中
\[
 U(v)=\frac{-w(1+\ln w)+2C/v+2(AB/v)\ln(AB/v)}v
 +k\left[2\ln(AB/v)\ln v+2\operatorname{Li}_2(A)+\ln^2 v+
  \operatorname{Li}_2(B)-\zeta_2-\frac{\ln^2 B}2\right].
\]
\(U(u)\) 由 \(A,C\) 互换得到。于是
\[
 p_1=\int dA\,dC\,H_0,\qquad
 j_1=\int dA\,dC\left[2H_D+2(2A\ln A+B\ln B)H_0-4C K_D-4B U(v)\right].
\]

## 3. 外层约化和检验

先单独计算 \(-4B[-w\ln w/v+k\operatorname{Li}_2(B)]\)。在固定 \(B\) 下用 \(B<v<1\) 积出 \(v\)，得到
\[
 4\int_0^1 dB\,B\ln B\left[-(1-B)\ln(1-B)+\frac{1+B^2}{1+B}\operatorname{Li}_2(B)\right]
 =-\frac{64}{27}\pi^2+\frac{\pi^4}{60}+\frac{757}{36}.
\]
余项换到 \(x=v,r=C/v\)，用 \(a=1/r\) 表示移动字母。除小角的基本函数外还需
\[
 \ln(1-Z)=G(0;r)+G(1;x)-G(a;x),\qquad
 \operatorname{Li}_2(Z)-\zeta_2=-G(1,0;r)+G(0;r)G(a;x)+G(a,1;x)-G(a,a;x).
\]
第二式通过对 \(x\) 求导并在 \(x=0\) 代入 \(Z=1-r\) 可证。用相同的移动字母消元与端点常数约化得到
\[
 p_1=\frac{13}4+2\zeta_3-\frac{\pi^2}2,
 \qquad
 j_1=-\frac{385}{108}\pi^2+\frac{133}{72}+\frac{29}{180}\pi^4+\frac{43}3\zeta_3 .
\]
独立的 NLO 结果 \(2 B_{qq_{\rm int}}\) 在背端的 \(1/\eta\) 系数等于 \(b_1\)。三个相点直接比较 \(K_D,K_E\) 的分段积分与闭式，最大绝对差低于 \(1.1\times10^{-43}\)。直接对 \((x,r)\) 二重积分，使用每半区 96 点五次幂端点加密，得到 \(c_1=0.936875316098083\)，绝对差约 \(7.6\times10^{-13}\)。

用 [完整的四体数值积分](../src/exch.cpp) 直接计算 \(\eta C_{\rm X}-(4b_1/3)\ln\eta\)。取 60 点六次幂加密，在 \(\eta=10^{-3},10^{-4},10^{-5},10^{-6}\) 时依次为 \(0.69026545,0.87332627,0.92378740,0.93453457\)。该量趋向背端常数较慢。[结果文件](../results/exch_back.json) 保留了三个网格及同点 NLO 偏差。运行命令如下。

```bash
python src/exch_back.py
python tests/test_exch.py -v
```

另外用较密网格把反冲变量继续推到 \(\eta=10^{-8}\)。下列独立命令使用同一内核，\(n=72,88\) 的两次结果不占常规运行的时间。

```bash
PYTHONPATH=src python - <<'PY'
from exch import points
from mpmath import mp
mp.dps=45
b=-mp.mpf(13)/8-mp.zeta(3)+mp.pi**2/4
for n in (72,88):
    for z,v in points(['0.9999999','0.99999999'],n,7).items():
        eta=1-mp.mpf(z)
        print(n,z,eta*v['B_abs_dev'],eta*v['C']-4*b*mp.log(eta)/3)
PY
```

|网格 \(n\)|\(\eta\)|\(\eta\lvert\Delta B_{\rm X}\rvert\)|\(\eta C_{\rm X}-(4b_1/3)\ln\eta\)|
|---|---|---|---|
|72|\(10^{-7}\)|\(1.10\times10^{-9}\)|0.936494894|
|88|\(10^{-7}\)|\(5.01\times10^{-11}\)|0.936494858|
|72|\(10^{-8}\)|\(3.14\times10^{-8}\)|0.936818169|
|88|\(10^{-8}\)|\(1.02\times10^{-9}\)|0.936817545|
