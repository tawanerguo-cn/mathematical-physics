// Instantiate the same production template over exact positive rationals.
// No floating-point square roots enter these checks.
#include "v20purespin_reference.hpp"
#include <cassert>
#include <cstdio>
#include <cstdlib>
#include <gmp.h>
#include <iostream>
#include <iomanip>
#include <string>
namespace checkspin {
struct Q {
    mpq_t t;
    Q(long k=0){mpq_init(t);mpq_set_si(t,k,1);}
    Q(const Q& b){mpq_init(t);mpq_set(t,b.t);}
    ~Q(){mpq_clear(t);}
    Q& operator=(const Q& b){mpq_set(t,b.t);return *this;}
    Q& operator+=(const Q& b){mpq_add(t,t,b.t);return *this;}
    friend Q operator+(const Q& a,const Q& b){Q u;mpq_add(u.t,a.t,b.t);return u;}
    friend Q operator-(const Q& a,const Q& b){Q u;mpq_sub(u.t,a.t,b.t);return u;}
    friend Q operator*(const Q& a,const Q& b){Q u;mpq_mul(u.t,a.t,b.t);return u;}
    friend Q operator/(const Q& a,const Q& b){
        Q u;assert(mpq_sgn(b.t));mpq_div(u.t,a.t,b.t);return u;
    }
    friend Q operator-(const Q& a){Q u;mpq_neg(u.t,a.t);return u;}
    friend Q sqrt(const Q& a){
        Q u;
        assert(mpz_perfect_square_p(mpq_numref(a.t)) && mpz_perfect_square_p(mpq_denref(a.t)));
        mpz_sqrt(mpq_numref(u.t),mpq_numref(a.t));mpz_sqrt(mpq_denref(u.t),mpq_denref(a.t));
        return u;
    }
    std::string text() const{
        size_t n=mpz_sizeinbase(mpq_numref(t),10)+mpz_sizeinbase(mpq_denref(t),10)+6;
        std::string s(n,' ');mpq_get_str(&s[0],10,t);
        s.resize(s.find('\0'));return s;
    }
    long double number() const{
        std::string s=text();auto p=s.find('/');
        long double x=std::strtold(s.c_str(),nullptr);
        if(p!=std::string::npos)x/=std::strtold(s.c_str()+p+1,nullptr);
        return x;
    }
};
}
int main(){
    using checkspin::Q;
    std::string str;
    while(std::cin>>str){
        Q x[14];long double w[14];double d[14];
        for(int j=0;j<14;j++){
            if(j && !(std::cin>>str))return 2;
            if(mpq_set_str(x[j].t,str.c_str(),10))return 3;
            mpq_canonicalize(x[j].t);
            w[j]=x[j].number();d[j]=double(w[j]);
        }
        Q a=purespin::tree(x[0],x[1],x+2,x+5,x+8,x+11);
        Q b=purespin::recursive(x[0],x[1],x+2,x+5,x+8,x+11);
        assert(mpq_cmp(a.t,b.t)==0);
        auto l=purespin::tree(w[0],w[1],w+2,w+5,w+8,w+11);
        auto f=purespin::tree(d[0],d[1],d+2,d+5,d+8,d+11);
        std::cout<<a.text()<<' '<<std::setprecision(24)<<l<<' '<<f<<'\n';
    }
}
