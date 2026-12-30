# 单态跨线软极点的角度投影

沿用 [singlet_eik.md](singlet_eik.md) 的四体测度、跨线干涉 \(G_s\) 和 \(\ell=\ln(s_{13}s_{24}/s_{14}s_{23})\)。去掉 \(\kappa\) 后五体 RR 的单极点是
\[
 {\cal P}(z)=\frac1{16}\int d\Pi_4\,W_z G_s\ell.
\]
四体 RV 是其负值。src/singlet_pole.cpp 解析积分相对方位角，用 Gauss–Legendre 对其余三维积分。

先生成探测对及余对。质量平方 \(x=\alpha\beta,\ y=(1-\alpha)(1-\beta)\)，\(0<\beta<\alpha<1\)。两对静止系的半角平方取 t 和 r，方位差为 \(\phi\)。有
\[
 d\Pi_4=(\alpha-\beta)^2d\alpha\,d\beta\,dt\,dr\,d\phi/(2\pi).
\]
设 \(A=\alpha(1-\beta), B=\beta(1-\alpha), H=2\sqrt{ABt(1-t)r(1-r)}, u=H\cos\phi\)。实测对是 12 时 \(s_{12}=x,s_{34}=y\)，跨线四个不变量为
\[
 s_{13}=Atr+B(1-t)(1-r)-u,\quad
 s_{14}=At(1-r)+B(1-t)r+u
\]
以及 \(t\mapsto1-t,u\mapsto-u\) 的两个。实测 13 时交换粒子 2,3。设 \(v=\beta/\alpha\)，则
\(z=v/[v+(1-v)^2t(1-t)]\)，
\(dv/dz=v(1-v)/[(1+v)z(1-z)]\)。
乘以 \(\alpha\) 及 \(x/(2z)\) 后计测量重数 2、4。无 delta 的包容检验另行积分 v。

令 \(F(\phi)=a+b\pm2\sqrt{ab}\cos\phi,\ M=\max(a,b),\ q=\sqrt{\min(a,b)/M}\)。则
\(\langle\ln F\rangle=\ln M,\ \langle\cos n\phi\ln F\rangle=-(\mp q)^n/n\)。
同线时 \(G_s\) 至多是 u 的三次式，直接取前四个 Fourier 分量。跨线时写成 \(P_3(u)/[(a_0-u)(b_0-u)]\)，作多项式除法和简单极点分解。对于负号形式的 \(F\)，有 \(1/F=(1+2\sum_{n\ge1}q^n\cos n\phi)/|a-b|\)。乘另一条正号形式的对数，平均后为 \([\ln M'+2\ln(1+qq')]/|a-b|\)。这完成所有角平均。r 积分按每个 \(\min,\max\) 的交换点以及两分母重合点分区，避免数值丢失。逐点极点只是解析抵消的共同核，表中的两个相反数由此生成。src/singlet_rv_mc.py 又通过直接采样检验它。

results/singlet_inc.csv 两套取向的最终包容值相对 JMS 的绝对差分别为 \(5.75\times10^{-7},1.31\times10^{-6}\)，高阶收敛较慢。results/singlet_pole_16.csv、32、48 保存三个网格，不把求积变化当严格误差界。
