"""IR2.9 rational correction, fixed A210 case 3 and A238 characters."""
from pathlib import Path
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'rounds/029'))
from mask import *
sys.path.insert(0,str(root/'brox/ad742051/computations/CP-A43'))
from good_chars import alphabeta
from collections import Counter
I=np.eye(5,dtype=np.int64)
dyad=((-1,0,0),(5,1,0),(1,2,0),(1,0,1))
mu=Fraction(119,215)

def rec(p,x):
    if not p:return [int(x<0)]
    if p==2:return [h2(x,-1),h2(x,2),0,h2(x,5)]
    f,v=kodd(x,p,PLACES[p][0])
    return [v%2,(f+(p%4==3)*v)%2]

def chars(p):
    if not p:return [(1,0)]
    if p==2:return [tuple(k2(a,g)%2 for a in (-51170,42)) for g in dyad]
    return [tuple(y%2 for y in x) for x in zip(*(kodd(a,p,PLACES[p][0]) for a in (-51170,42)))]

def lift_matrices(p,frame,G):
    A,gs,_=local_data(p)
    if p==2:
        assert 501==pow(5,85,512)
        gs=[(chi,2*(a+85*b),0,1) for chi,a,b in dyad]
    A=mul(A,(1,0,0,3 if frame else 1),256)
    lifts=[]
    for g,h in zip(gs,G):
        a=mul(mul(inv(A,256),g,256),A,256)
        if a[3]%4==3:a=tuple(-x%256 for x in a)
        assert tuple(x%64 for x in a)==h
        lifts.append(a)
    return lifts

def evaluate(p,G,K,B):
    beta=np.stack([(B[tuple(x%32 for x in g)]+trans(k-eps(g)))[:,9]%32 for g,k in zip(G,K)])
    allowed=[alphabeta(g,2*b%32) for g,b in zip(G,beta)]==chars(p)
    D=np.vstack([sym(g,256)-I for g in G])
    v=solve_many(D,(2*beta%32).reshape(-1,1),32)
    assert v is not None and not np.any((D@v-(2*beta).reshape(-1,1))%32)
    Q=(beta-(D//2@v).reshape(-1,5))%32
    assert not np.any(Q%16)
    Q=Q//16
    if p==2:assert not np.any(Q[2])
    mask=local_bits(B,p,G,K,3)
    assert mask%512==sum(int(x)<<j for j,x in enumerate(cup_matrix(p)@Q.ravel()%2))
    if p not in (0,2,3):return allowed,mask,None
    out=tuple(int(np.array(rec(p,x))@Q[:,j])%2 for j,x in [(3,Fraction(30)),(4,mu)])
    row=sum(np.array(rec(p,x))@(D//2)[j::5] for j,x in [(3,Fraction(30)),(4,mu)])
    coeff=solve_many(D.T,row[:,None],32)
    independent=coeff is not None
    if independent:assert not np.any((D.T@coeff-row[:,None])%32)
    assert independent
    for column in AV[:,:,9]:
        # A change by STEP in a root offset adds d(column) to beta.
        delta=(D@column).reshape(-1,5)%32
        assert not np.any((delta-(np.array([det(g,32)-1 for g in G])[:,None]*column))%32)
        v1=(v[:,0]+2*column)%32
        assert not np.any((beta+delta-(D//2@v1).reshape(-1,5)-16*Q)%32)
    return allowed,mask,(out,independent,tuple(map(int,v[:,0])),tuple(map(int,Q[:,3])),tuple(map(int,Q[:,4])))

def main():
    B=verify_global()
    sets={};raw={}
    for p in (2,3,5,7,17,43,0):
        sets[p]=[];raw[p]=[]
        for G,K,frame,r,o in variants(p,(-1,1)):
            if p==5 and (o[1]%2 or o[2]%2!=1):continue
            G=lift_matrices(p,frame,G)
            allowed,mask,result=evaluate(p,G,K,B)
            item=(mask,result,frame,r,o)
            raw[p].append(item)
            if allowed:sets[p].append(item)
        print(p,'A210',len(raw[p]),'A238',len(sets[p]),'bound masks',sorted({hex(h[0]) for h in sets[p]}))
    def masks(source,except_p=None):
        ans={0}
        for p in source:
            if p!=except_p:ans={x^a[0] for x in ans for a in source[p]}
        return ans
    for name,source in [('A210',raw),('A210+A238',sets)]:
        surviving={x for x in masks(source) if x<16}
        print(name,'after global torsion and auxiliary reciprocity',surviving)
        assert surviving=={3}
    total=0
    for p in (2,3,0):
        possible=masks(sets,p)
        hits=[a for a in sets[p] if a[0]^3 in possible]
        print(p,'Artin vectors',rec(p,Fraction(30)),rec(p,mu),'bound cases',len(hits))
        assert {a[1][:2] for a in hits}=={((int(bool(p)),0),True)}
        for mask,(out,ind,v,q3,q4),frame,r,o in hits:
            print(' frame',frame,'r',r,'offsets',o[:3],'v',v,'q3',q3,'q4',q4,'bits',out)
        total+=16*sum(hits[0][1][0])
    print('rational subtotal at 2,3,infinity mod 32',total%32)
    assert total%32==0
if __name__=='__main__':main()
