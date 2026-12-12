#ifdef NDEBUG
#error Certificate checks require assertions
#endif
// Enclose H f by directed AGM arithmetic. Input rows: j,n,m,distinct primes of R.
#include <mpfr.h>
#include <gmpxx.h>
#include <cassert>
#include <iostream>
#include <sstream>
#include <set>
using namespace std;
constexpr auto D=MPFR_RNDD, U=MPFR_RNDU;
struct F {
    mpfr_t x;
    F(){mpfr_init(x);}
    ~F(){mpfr_clear(x);}
    F(const F&)=delete;
    operator mpfr_ptr(){return x;}
};
void endpoint(F &out,F &width,mpz_class L, unsigned m,mpfr_rnd_t dir){
    auto rev=dir==D?U:D;
    F t,one,r,s,a,b,c,z,g,pi,A,B;
    mpfr_set_ui(one,1,D);
    assert(mpfr_set_z(t,L.get_mpz_t(),D)==0);
    mpfr_div_2ui(t,t,m,D);
    assert(mpfr_sub(r,one,t,D)==0);
    mpfr_sqrt(s,r,dir);
    mpfr_agm(a,one,s,dir);
    mpfr_sqrt(s,t,dir);
    mpfr_agm(b,one,s,dir);
    mpfr_const_pi(pi,rev);
    mpfr_mul(width,a,b,dir);
    mpfr_div(width,width,pi,dir);
    // a,b bound opposite ends of the AGM pair for the ordinary integral.
    mpfr_set(a,one,D);
    mpfr_sqrt(b,r,rev); mpfr_set(A,one,D); mpfr_sqrt(B,r,dir);
    mpfr_div_2ui(g,t,1,D);
    for(int i=0;i<=8;i++){
        mpfr_sub(c,a,b,dir);
        if(mpfr_sgn(c.x)<0){assert(dir==D);mpfr_set_zero(c,1);}
        mpfr_div_2ui(c,c,1,dir);
        mpfr_sqr(z,c,dir);
        mpfr_mul_2ui(z,z,i,dir);
        if(i==8){
            if(dir==U){
                assert(mpfr_cmp_ui_2exp(c,1,-1)<=0 && mpfr_cmp_ui_2exp(r,1,-1)>=0);
                mpfr_mul_ui(z,z,8,U); mpfr_div_ui(z,z,7,U);
                mpfr_add(g,g,z,U);
            }
            break;
        }
        mpfr_add(g,g,z,dir);
        mpfr_add(z,a,B,dir); mpfr_mul(B,a,B,dir);
        mpfr_div_2ui(a,z,1,dir); mpfr_sqrt(B,B,dir);
        mpfr_add(z,A,b,rev); mpfr_mul(b,A,b,rev);
        mpfr_div_2ui(A,z,1,rev); mpfr_sqrt(b,b,rev);
    }
    mpfr_add(out,g,width,dir);
    mpfr_mul_2ui(out,out,m,dir);
}
int main(int argc,char**){
    string line;
    while(getline(cin,line)){
        istringstream row(line);
        unsigned j,n,m,p;
        assert(row>>j>>n>>m);
        assert(n>0 && m>=5);
        mpz_class H=mpz_class(1)<<m,L,R,T=24;
        mpz_ui_pow_ui(L.get_mpz_t(),3,n);
        R=H-L;
        assert(R>L);
        set<unsigned> seen;
        while(row>>p){
            assert(p>3 && p<1000000 && R%p==0 && seen.insert(p).second);
            for(unsigned k=2;k*k<=p;k++)assert(p%k);
            T*=p;
        }
        // Use u=0 mod 24 and H mod T/24 instead.
        mpz_class M=T/24,inv,base;
        mpz_class a=24;
        assert(mpz_invert(inv.get_mpz_t(),a.get_mpz_t(),M.get_mpz_t()));
        base=24*((H*inv)%M);
        mpfr_set_default_prec(m+(argc>1?320:160));
        F lo,hi,wl,wh,tmp;
        endpoint(lo,wl,L,m,D); endpoint(hi,wh,L,m,U);
        assert(mpfr_cmp(lo,hi)<=0 && mpfr_sgn(wl.x)>0 && mpfr_cmp(wl,wh)<=0);
        mpz_class cut;
        mpfr_get_z(cut.get_mpz_t(),lo,D);
        assert(cut>=base);
        mpz_class left=base+((cut-base)/T)*T,right=left+T;
        mpfr_sub_z(lo,lo,left.get_mpz_t(),D);
        mpfr_z_sub(hi,right.get_mpz_t(),hi,D);
        assert(mpfr_sgn(lo.x)>0 && mpfr_sgn(hi.x)>0);
        mpfr_min(tmp,lo,hi,D);
        mpfr_div(tmp,tmp,wh,D);
        mpz_class lower;
        mpfr_get_z(lower.get_mpz_t(),tmp,D);
        cout<<"j "<<j<<" T "<<T<<" lower for H*S_min "<<lower<<endl;
    }
}
