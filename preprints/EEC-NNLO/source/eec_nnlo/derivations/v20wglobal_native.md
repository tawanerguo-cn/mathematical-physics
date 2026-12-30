# 原生 7、13 项的普通多重 ζ 值

[原生无总质量分支](v20rfnative.md)的两次角积分若先化为 Gauss 函数，能量推前的末轴会出现 \(1/2\)。这里把第一角的非整数幂留作一个 Schwinger 参数，再按两角共同的正射线选路。对[四体反演式 (2)](v20rfour.md)任意固定 \(N\ge0\)，原始 \(I=(7,13)\) 的 \([b^j]\) 只需要权不超过 \(5+j\) 的普通多重 ζ 值。联合面和 \(W^{-\rho}\) 的共同常数项计入此界。下文的固定主项核对只用到 \(j\le0\)。

## 1　分开角变量

令 \(h=1+b\)。取一般射影能量 \((x,y,r,s)\)，保留 \(\Sigma=x+y+r+s\)、\(J_7=x+y+r\) 和 \(J_{13}=x+r+s\) 的幂。测量向量为 \(0,e\)，\(e^2=1\)。两条未测腿分别取 \(u,\sqrt D\,w\)，其中
\[
 D=u^2,\quad E=(u-e)^2,\quad L=w^2,\quad M=(w-\hat u)^2 .
\]
两质量为
\[
 A=xy+xr D+yr E=xr(D+p+qE),\qquad
 T=D B,\qquad B=xr+xsL+rsM,\quad p=y/r,\ q=y/x .
\]
第二个向量的测度给 \(D^h\)，和 \(T^{-1}\) 中的 \(D^{-1}\) 合为 \(D^b\)。原测度 \(d^{2h}u\,d^{2h}w/\pi^{2h}\) 下，另外的公共因子是 \(8e^{-3\gamma_E b}/[h\Gamma(h)]\)。能量权、已有外分母和共同的射影补幂照[原始公式](v20rfour.md)使用。

[原始输入复核](../results/v20wglobal_native_check.json)覆盖 61373 行。角幂按 \(02,03,12,13,23\) 排列，12 至少为 \(-1\)，13 非负，03、23 至多一条为 \(-1\)，另一条非负。反演乘子只增加角分子，不能破坏这些条件。绕 \(\hat u\) 平均 \((\sqrt D\,w-e)^{2m}\) 时，沿用[任意阶配对公式](v20rfnative.md)，即将距离平方的 m 次幂换成
\[
 \sum_{j=0}^{\lfloor m/2\rfloor}\binom m{2j}
 \left[1+DL-\frac{(1+D-E)(1+L-M)}2\right]^{m-2j}
 \left[\frac{(4D-(1+D-E)^2)(4L-(1+L-M)^2)}{16}\right]^j
 \frac{(1/2)_j}{(h-1/2)_j}.
\]
该系数在 \(b=0\) 正则。结果是两角中整数幂的有限乘积，另保留第一角的 \(D^b\)。

## 2　第一角最多耗费一个权单位

令 \(A_\nu,K_\nu,Z_\nu\) 分别为 \(D^{b-\nu}\) 除以 \(D+p+qE,\ E(D+p+qE),\ E\) 的角积分，测度为 \(d^{2h}u/\pi^h\)，其中 \(\nu\in\mathbb Z\)。正次 E 用 \(E=-(D+p)/q\) 模 \(D+p+qE\) 的关系消去。无分母余项只剩 D 的幂乘角多项式，按无尺度积分取零。若有 \(E^{-1}\)，用
\[
 p K_\nu=Z_\nu-K_{\nu-1}-q A_\nu
 \tag{1}
\]
向任一方向递推到 \(K_0\)。这样只需三个类型 \(A_\nu,K_0,Z_\nu\)，递推只除单项式。对 Z 直接有
\[
 Z_\nu=
 \frac{\Gamma(\nu-2b)\Gamma(1+2b-\nu)\Gamma(b)}
      {\Gamma(\nu-b)\Gamma(1+3b-\nu)}.
\]
前两组相同整数平移的比值在原点正则，只留一次 Gamma 极。

对 \(A_\nu\) 取 \(m=0\)，对 \(K_0\) 取 \(m=1,\nu=0\)。固定 A 的 Schwinger 参数为 1，给 D、E 两项依次加 \(xr a,\ yr d\)，其中 \(m=0\) 时令 d 为零并去掉对应积分。记
\[
 X=x(1+a)+y(1+d),\qquad F=X+r(1+a)(1+d).
\]
总二次型的精度是 \(rX\)，平移后的常数是 \(xyF/X\)。角积分为
\[
 xr\,(xr)^{\nu-b}(yr)^m
 \frac{\Gamma(\nu+m-2b)}{\Gamma(\nu-b)}
 \int_0^\infty a^{\nu-b-1}\,da
 \int [dd]_m\;(rX)^{-h}(xyF/X)^{2b-\nu-m},
 \tag{2}
\]
其中 \([dd]_1=dd\)，\([dd]_0\) 表示代入 \(d=0\)。公式先对独立指数取收敛域，再延拓到目标值。第一角原有 \(1/(xr)\) 的单项式在还原 A 时另外乘回。

\(A_\nu\) 的 Gamma 比对每个整数 \(\nu\) 正则，只需 a 一轴。关键是先作式 (1)，使 K 型只剩 \(K_0\)。其两轴前
\[
 \Gamma(1-2b)/\Gamma(-b)=-b\,\Gamma(1-2b)/\Gamma(1-b)
\]
带一次零点。因而三类均只耗费一个权单位，\(\nu\) 多大也不影响这一点。

## 3　第二角最多耗费一个权单位

第二角的基本积分记为 \(P,L_*,M_*\)，分母分别为 \(B,LB,MB\)。当 \(M^{-1}\) 与 L 的正次同时出现，以
\[
 L=B/(xs)-r/s-rM/x
\]
约去所有正次 L，反向同理。含 B 因子的项约掉质量后只有单中心角幂，故无尺度。保留极点的系数只用能量单项式。若 L、M 幂均非负，平移 \(w\) 到 \(r\hat u/(x+r)\)，作各向同性角矩。多项式余项除以 \(B=s(x+r)(w_{\rm shift}^2+\mu)\) 后，可置 \(w_{\rm shift}^2=-\mu\)，其中 \(\mu=xr J_{13}/[s(x+r)^2]\)。配对分母 \((h)_j\) 在原点正则。该支允许额外因子 \(x+r\)。

对 \(L_*,M_*\)，分别取 \(z=x,r\)，给相应角分母加 Schwinger 参数 \(szc\)，得到
\[
 Y=x+r+zc,\qquad H=Y+s(1+c),\qquad
 sz\,\Gamma(1-b)\int_0^\infty (sY)^{-h}(xr H/Y)^{b-1}\,dc .
\]
P 支的无极点公式是 \(\Gamma(-b)[s(x+r)]^{-h}[xrJ_{13}/(x+r)]^b\)。前两支各需一轴且 Gamma 正则，后一支无轴、至多一个极。两个角的 Gamma 比与公共规范相乘时，Euler 常数消去。

## 4　能量与角参数一起选路

[选路程序](../src/v20wglobal_native.py)在 \(\Sigma,J_7,J_{13}\) 和上述角因子上同时作正射线消元。所有外分母已有的重数均可改变。固定一个射影能量后还有三条能量轴。结合前两节，最高权为 \(3+1+1+j\)。辅助幂与共同参数照[一般方向常数项](v20rfglobal.md)处理。原来取 \(x=1\) 时的 \(r^\eta\) 若更换射影规范，对应的是 \((r/x)^\eta\)，无额外非单项因子。

[九条路径](../results/v20wglobal_native.json)中的 A、K、Z 表示第一角的三类，P、L、M 表示第二角的三类。下表的极阶已计入 K 型的一阶零点。轴次序按 slots 命名，正反切向点和必要取交步骤见路径库。

|支路|轴次序|轴数|显式极阶上界|
|---|---|---:|---:|
|AP|cdab|4|1|
|AL|ecbad|5|0|
|AM|decab|5|0|
|KP|edcab|5|0|
|KL|edcabf|6|−1|
|KM|ecbafd|6|−1|
|ZP|cab|3|2|
|ZL|dcab|4|1|
|ZM|dcab|4|1|

[独立重检](../tests/v20wglobal_native_check.py)从两次配方的行列式重建因子表。加上下节的联合面一条，共 62 个非空切向尺度，57 个只含负单位根，5 个只含正单位根。因此可逐层应用[单符号判据](v20wglobal.md)，得到普通多重 ζ 值。第二角无需极点时才使用 \(x+r\)，有角极点的路径不额外加入这一项。整个构造避开了原角 Gauss 函数同时向能量轴投影时的中点字母。

## 5　共同极点与切口主项

按[原生法扇审计](v20rfnative.md)及[一般联合面公式](v20rfglobal_mix.md)，普通角值在 \(\rho=0\) 下计算，先保留 \(r^\eta\) 的共同常数。若带 23 极点且联合面可达，补上 \(\operatorname{FP}_{\rho=0}C(\rho)/\rho\) 并把真极点传回父式。这里的端点坐标就是 \(r=x_2/x_0\)。这使补偿无需额外的 \(\log 2\) 换元项。

对任意整数 \(i,j\) 和正整数 l，联合面的非整数 Gamma 部分为
\[
 \frac{\Gamma(\rho-j-b)\Gamma(1+b+j-\rho)\Gamma(b)}
 {\Gamma(\rho-j)\Gamma(1+2b+j-\rho)}
 \frac{\Gamma(w)\Gamma(l-w)}{\Gamma(h)\Gamma(l)},\qquad
 w=1+2b+i+j-\rho .
\]
第一组两个同整数平移的 Gamma 比在一般方向上正则，至多由 \(\Gamma(b)\) 留一极。第二组分子两项至多一项有极。来自联合伸缩的显式 \(1/\rho\) 再加一极。余下 Y、S 两轴的因子仅有
\[
 Y,\ S,\ 1+Y,\ 1+S,\ 1+Y+S .
\]
这就是 joint 路径，故合计仍至多五个权单位。上述计数容许 \(j<0\) 及共同极点的一阶导数。对原生输入，[重检记录](../results/v20wglobal_native_check.json)还逐行确认 \(X_2-d_{02}-d_{12}+1\ge0\) 的下界，新增角乘子保持此界。这里的 \(j\) 是角整数，不是 Laurent 次数。

最后，[例外切口](v20rfglobal_mix.md)留下的 \(I_*,\mathcal U,\mathcal Z\) 分别由[第一表](../results/v20endFAstar.json)、[第二表](../results/v20edgeU.json)、[第三表](../results/v20edgeZ.json)给出。程序直接读取各表合并后的精确表达式，验证到 \(b^0\) 每个系数都只含普通多重 ζ 值，且满足 \(5+j\) 界。三表常数项实有最高权依次为 4、5、4。投影系数在原点正则，故任意 N 复用它们到有限项无需增加权。

复算时在 eec_nnlo 目录执行

~~~powershell
$env:PYTHONPATH = "$PWD\build\lib;$PWD\src"
python src/v20wglobal_native.py
python tests/v20wglobal_native_check.py
~~~

这一步与[有整数总质量时的 Gram 下降](v20wglobal_gram.md)合并，给出 7、13 两种来源到有限项的统一 \(5+j\) 界。未计算任意 N 的逐色有理坐标。
