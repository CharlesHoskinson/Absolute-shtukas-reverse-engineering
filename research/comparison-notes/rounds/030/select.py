from binary import *
from artin import Tame
for p in [3,7,43]:
    tm=Tame(p)
    for sgn in [1,9]:
        ori=sgn*(1 if p==7 else -1)%32
        zg,ig,s2g,_=tm.orientation(ori)
        o2=tm.offset(tm.unit(s2g),2,2,ori)
        if p==3:
            wl=(Fraction(-1,8),Fraction(tm.zt-s2g))
            wm=tm.one
            ol=tm.offset(wl,Fraction(215,96),8,ori)
            om=0
        if p==7:
            ol=tm.offset(tm.unit(-zg),Fraction(215,96),8,ori)
            om=1
        if p==43:
            wm=(Fraction(-1,8),Fraction(tm.N,16)-s2g)
            om=tm.offset(wm,Fraction(119,215),8,ori)
            ol=4
        # offset for inverse root in relation to the unreduced negative log
        if p in (3,7):
            can=tm.powm(tm.mono(Fraction(96,215)),Fraction(-1,8))
            if p==7:wl=tm.unit(-zg)
            ol=next(j for j in range(8) if tm.eq(wl,tm.prod(can,tm.rootunity(Fraction(j*pow(ori,-1,8),8)))))
        G=next(x[0] for x in variants(p,(-1,1)) if x[2]==0)
        K=(ori*local_data(p)[2]*np.array([1,-1,1,1,1,1])+np.array([p-1,0])[:,None]*np.array([o2,ol,om,0,0,0]))%32
        print(p,ori,(o2,ol,om),K.tolist(),flush=True)
        assert allowed(p,G,K)
        print('bit',relation(p,G,K))
        assert relation(p,G,K)==(1 if p==3 else int(sgn==9))
        for j in range(6):
            L=K.copy();L[0,j]=(L[0,j]+[4,16,16,1,1,1][j])%32
            assert relation(p,G,L)==relation(p,G,K)
        for j in {3:[],7:[2],43:[1]}[p]:
            L=K.copy();L[0,j]=(L[0,j]+8)%32
            assert relation(p,G,L)==relation(p,G,K)
G=[(63,0,0,1)]
K=np.array([[0,18,0,0,0,0]])
assert allowed(0,G,K)
print('real candidate',relation(0,G,K))
assert relation(0,G,K)==0
