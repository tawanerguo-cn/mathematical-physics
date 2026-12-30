"""C4^0 antenna and identical-line interference in invariant form."""
def c40(a,b,c,d,h,f):
    # s12, s13, s14, s23, s24, s34. q^2=1
    t=a+b+d
    u=b+c+f
    v=d+h+f
    k=(a*f-c*d)*(a+c+d+f)
    nt=k+b*h*(c-a-d-f)
    nu=-k+b*h*(a-c-d-f)
    nv=2*h*(b*h-(a+c)*(d+f))
    m=2*b*(a+d)*(c+f)
    return -(m/(t*u)+nt/(t*v)+nu/(u*v)+nv/(v*v))/(2*d*f)

def c40_lit(a,b,c,d,h,f):
    def term(a,b,c,d,h,f):
        t=a+b+d
        u=b+c+f
        v=d+h+f
        return (-a*b*c/(2*d*f*t*u)+b*h*(c-a)/(2*d*f*u*v)-b*h**2/(2*d*f*v**2)
                -a*b/(d*t*u)+(-a*c-a*f-a*a+b*h)/(2*d*t*v)
                +(a*c+a*f+a*a+b*h)/(2*d*u*v)-b/(2*t*u)
                +h*(a+c)/(d*v**2)+(c-a)/(2*t*v))
    return term(a,b,c,d,h,f)+term(c,b,a,f,h,d)
