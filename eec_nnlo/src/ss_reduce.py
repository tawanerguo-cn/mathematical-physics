import sympy as p
K,u,w,J=p.symbols("K u w J")
S=1-K+u
V=K*K-4*u
D2=w*V
alpha=u*(K-2)/V
beta=(K-2*u)/V
a=D2*alpha**2+S*u/2*(1-w)*(1-K*K/V)
b=D2*2*alpha*beta+S*u/2*(1-w)*(4*K/V)
c=D2*beta**2-S*u/2*(1-w)*4/V
G=2*K*J-4+2/K*((2*(2+u)*S+D2)*J+2*(1/u-1)*((D2*alpha-a)*J+(D2*beta-b)-c*K/2))-2/u*(a/u+b*J+c)
G=p.collect(p.cancel(G),J)
print(p.factor(p.diff(G,w)))
for W in (0,1,p.Rational(1,3)):
 g=G.subs(w,W)
 print(W,'J',p.factor(p.diff(g,J)), 'c',p.factor(g.subs(J,0)))
