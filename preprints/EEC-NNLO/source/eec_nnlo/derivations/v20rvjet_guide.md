# 三圈一圈三重共线各拓扑接口

当前完整交付为[六色总表](../results/v20rvjet_audit.json)，由 [v20rvjet_audit.py](../src/v20rvjet_audit.py) 生成。表内已合并 FFf、FAf、Fff。按颜色读取 X_RV 即取 \(\epsilon^1\) 的实虚切割贡献，详细约定和独立检验见[总表说明](v20rvjet_audit.md)。

先读 [v20rvjet.md](v20rvjet.md) 第 1 至 3 节，再看 [v20rvjet_exact.md](v20rvjet_exact.md) 的常系数连接。所有程序在 eec_nnlo 根目录，设置 PYTHONPATH 为 build/lib 与 src，OPENBLAS_NUM_THREADS 为 1。

## 输入

~~~python
from v20rvjet_scalar import rows, lower
for color,E,N,raw in rows():
    if color not in ('FFF','FFA','FAA') or N not in mine: continue
    for (core,k,X,Z,A,nu,eta),d,w in lower(E,N,raw):
        pass
~~~

原始族的唯一键为 (color,E,N)。E 是外分母掩码，不得去掉重复元素。N 是按环动量方向的掩码链。lower 已包括 E 的分母与 \(\eta_j!\)，每条记录的权为
\[
 w(4+2b)^d\Gamma(A-b)\prod_{\ell=0}^2 s_\ell^{\mathrm{core}_\ell}
 F^{-k}\prod_{i=0}^2x_i^{X_i}(1-x_i)^{-Z_i}
 \int_{\Delta_I}\frac{\alpha^\nu{\cal F}_I^{\,b-A}}
 {\prod_{j\in J}\Lambda_j^{1+\eta_j}}.
\]
\(I\) 是 N 中小于 8 的前缀，含 0。\(J\) 是其余元素。将 N 当集合位掩码，\({\cal F}_I=\sum_{i<l\in I}\alpha_i\alpha_l\,s_{N_i\triangle N_l}\)，若掩码不足两位则对应 s 为零。 \(\Lambda_j=\sum_{i\in I}\alpha_i\sum_{k\in N_j\triangle N_i,k<3}x_k\)。内部三边 \((s_0,s_1,s_2)=(p,q,f)=(s_{01},s_{02},s_{12})\)，\(F=p+q+f\)，硬边 \((x_0,x_1,x_2)=(x,y,r)\) 且和为 1。若用齐次约化 F=1，必须还原公共 \(F^{-2+b}\)。

测量及归一化按 v20rvjet.md 第 2 节。原始标签 01、02、12 三项都要加。使用 \(P,v\) 角变量时取 \(u=1-v,t=1-P,\rho=1-tu\)，则
\[
 F=1,\quad p=1-t,\quad q=t(1-z),\quad f=t z,\quad
 x=(1-t)w/\rho,\quad y=(1-t)(1-w)/\rho,\quad r=t(1-u)/\rho .
\]
\(z=1-T\) 是内部变量。给定 u,w 后 \(z=m+2\sqrt{u(1-u)w(1-w)}\cos\phi\)，\(m=u+w-2uw\)，角分布为归一化的 \((1-\cos^2\phi)^{b-1/2}d\cos\phi\)。若内部 p 约定变成参考 12，将标签 0、2 对换，即 core、X、Z 都反向。只在 Feynman 掩码也对应反向的情况下将 \(\nu\) 反向，\(\Lambda\) 需重算。

## 返回

各路各用一个 JSON 文件，必须含下面两个字段。若只完成部分 E，请在 families 中仅列已计算的。最终汇总按三元键查漏和去重。来自五边形收缩的子项另列在其原五边形的结果内。

~~~json
{"families":[["FFF",[3,7,11],[0,1,3,7]]],
 "A3_RV_b":{"FFF":{"-6":"0","-5":"0","-4":"0","-3":"0","-2":"0","-1":"0","0":"0","1":"0"}}}
~~~

每色是该路全部已列族的小计，以上仅示格式。系数为 sympy.sympify 能直接读取的字符串。取 b 负六次到正一次，缺省零也可。保留 Born、裸 RV 和 \(\alpha_s/(2\pi)\) 的 A 约定，不乘 16，不换 \(\epsilon\)。总归一 \(e^{-3\gamma_E b}\cos(\pi b)/(2(1+b)\Gamma(1+b))\)，用极坐标时另有一个 \(1/\Gamma(1+b)\)。v20rvjet_rat.norm() 已含这两个 Gamma 分母。各路都从自己的原始键完整求和，不再另加 v20rvjet_split 等历史数表。

## 可复用的程序

- 03、013、07、0715 可从 v20rvjet_aan.plain、v20rvjet_exact.basic 和 v20rvjet_cont.three 起步。013 的 \({\cal F}=p\alpha_0\alpha_2\)，0715 的 \({\cal F}=F\alpha_0\alpha_1,\Lambda=\alpha_0\)。二者的圈 Gamma 商可直接调用 v20rvjet_aan.alpha_rational。03、013 的 core[0] 须再减 A 并给 p 加 b 次幂，07、0715 仅增加整体 \(F^{b-A}\)。分母只有一个外补因子时优先选让它等于 \(1-r\) 的参考对。
- 037、017、03715、01715 可参照 v20rvjet_aan.rot、eiks 和 v20rvjet_lambda。v20rvjet_ix、ireduce、iweight、ifinal 还处理 \(1/(1-x)\)、角 Gram 负一次的插入。iweight 当前的 terms 输入是五边形收缩，使用时应改成各自原始行。
- 含线性 eikonal 分母的 01311、0311 等参照 v20rvjet_atri、v20jpent_kummer 和 v20jpent_eik。实际字母有 0、1、2 的 Euler 末两层可复用 v20rvjet_astage.grouped、v20rvjet_afinal。
- 0137 的普通盒由 rv 负责。外部五边形消元时，普通盒格式见 v20jpent_boxinput.boxinput，须注明原标签与测量。
- v20rvjet_rat 的 R 表示精确有理函数，Gamma 分拆为有理系数和去掉 Euler 常数的形式幂级数指数。v20rvjet_ibp.finish 默认两次 Euler，各次带补偿 b。v20rvjet_aweight.cv 将输入向右移 3 阶后截断至 8 项。三次 Euler 的末端指数是 n+h−6，两次为 n+h−5。须检查负幂下界及所需权重。

