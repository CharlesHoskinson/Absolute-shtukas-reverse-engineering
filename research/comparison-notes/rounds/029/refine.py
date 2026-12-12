from mask import *
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'brox/ad742051/computations/CP-A43'))
from good_chars import alphabeta
def act(p,G,K):
    if p==0:want=[(1,0)]
    elif p==2:want=[tuple(k2(a,g)%2 for a in (-51170,42)) for g in ((-1,0,0),(5,1,0),(1,2,0),(1,0,1))]
    else:want=[tuple(y%2 for y in x) for x in zip(*(kodd(a,p,PLACES[p][0]) for a in (-51170,42)))]
    actual=[alphabeta(g,2*(B[tuple(x%32 for x in g)]+trans(k-eps(g)))[:,9]%32) for g,k in zip(G,K)]
    return want==actual
B=verify_global()
for p in (2,3,5,7,17,43,0):
    masks=set()
    for G,K,frame,r,o in variants(p,(-1,1)):
        if p==5 and (o[1]%2 or o[2]%2!=1):continue
        if not act(p,G,K):continue
        q=differences(B,G,K)
        f=int(q[-1,3])
        if p==5:
            F,I=kodd(PARAMS[1],p,PLACES[p][0])
            f^=(F*int(q[1,1]+q[1,2])+I*int(q[0,1]+q[0,2]))%2
        masks.add((frame,r%4,f))
    assert masks and (p not in (0,3,7,43) or {x[-1] for x in masks}=={0})
    print(p,sorted(masks))
# Resolve remaining phase at five using actual A43 tangent / isogeny roots.
from artin import Tame,matgen
for p,sign in it.product((5,43),(1,-1)):
    tm=Tame(p)
    found=[]
    for sw in (1,3):
        gs=matgen(p,sw)
        for ori in range(1,32,2):
            r,s,_,_,_,r8=tm.leads(ori)
            can=tm.powm(tm.mono(Fraction(96,215)),Fraction(-1,8))
            ol=next(j for j in range(8) if tm.eq(r8,tm.prod(can,tm.rootunity(Fraction(j*pow(ori,-1,8),8)))))
            om0=tm.offset(s,Fraction(119,215),2,ori)
            o2=tm.offset(tm.unit(tm.orientation(ori)[2]),2,2,ori)
            ratio=tm.rootunity(Fraction(-1,8))
            if (sw==1) != (sign==-1):ratio=tm.neg(ratio)
            f1=tm.prod(tm.powm(r8,-2),ratio)
            assert tm.eq(tm.powm(f1,2),s)
            true_om=tm.offset(f1,Fraction(119,215),4,ori)
            for om in (om0,om0+2):
                if om!=true_om:continue
                off=np.array([o2,ol,om,0,0,0])
                K=(ori*local_data(p)[2]*np.array([1,-1,1,1,1,1])+np.array([p-1,0])[:,None]*off)%32
                if np.any((K-np.array([eps(g) for g in gs]))%STEP) or (p==5 and (ol%2 or om%2!=1)):continue
                if not act(p,gs,K):continue
                q=differences(B,gs,K)
                F,I=kodd(PARAMS[1],p,PLACES[p][0])
                found.append((sw,ori,ol,om,int(q[1,3]),(F*int(q[1,1]+q[1,2])+I*int(q[0,1]+q[0,2]))%2 if p==5 else 0))

    bits={x^y for *_,x,y in found}
    assert len(found)==(0 if (p,sign)==(43,-1) else 8)
    assert bits=={(5,1):{1},(5,-1):{0},(43,1):{0},(43,-1):set()}[p,sign]
    print('p,sign,count,frames,bits',p,sign,len(found),sorted({(s,r%8,a,b) for s,r,a,b,_,_ in found}),sorted(bits))
