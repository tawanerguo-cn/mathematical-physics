import sympy as s
A,B,u,X,Y=s.symbols('A B u X Y')
S=1-A-B+u
def dot(a,b):
    if a>b:a,b=b,a
    return {('a','a'):0,('b','b'):0,('k','k'):2*u,('a','b'):S,('a','k'):B-u,('b','k'):A-u,('a','r'):X,('b','r'):Y,('k','r'):0,('r','r'):-2*u}[a,b]
def tr(w):
    if not w:return 1
    return sum((-1)**(i+1)*dot(w[0],w[i])*tr(w[1:i]+w[i+1:]) for i in range(1,len(w)))
six=s.factor(sum(tr('ar'+p+q+'rb') for p in 'ak' for q in 'bk'))
print('six',six)
H=s.factor(((1-B)*X**2-B*X*Y+u*(B*A-u))/(2*B**2)+((1-A)*Y**2-A*X*Y+u*(B*A-u))/(2*A**2)-six/(4*A*B))
F=(A*B-u)*(1/B**2+1/A**2)+2*(1+u)*S/(A*B)
print('H',s.collect(s.expand(H),[X,Y]))
print('G',s.factor(3*(F-H/u)/2))
print('pol check', s.factor(H.subs({X:(B-u),Y:(A-u)})))
avg={X**2:(B-u)**2/3,Y**2:(A-u)**2/3,X*Y:((A-u)*(B-u)-2*S*u)/3}
print('avg',s.factor(s.expand(H).subs(avg,simultaneous=True)-u*F/3))
print('diff',s.factor(s.expand(H).subs(avg,simultaneous=True)*3/u-F))
