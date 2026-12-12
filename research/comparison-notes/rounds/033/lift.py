from pathlib import Path
import sys
root=Path(__file__).resolve().parents[2]
sys.path.insert(0,str(root/'brox/37858588/computations/CP-IR01'))
from check_a45 import *
def chars(g):
 a,b,c,d=g
 return (c//2%2,(a-1)//2%2,chi_two(g),b//2%2)
def run(pure=False):
 sys.path.insert(0,str(root/'brox/37858588/computations/CP-IR02'))
 import check_quadratic as ir
 ph=ir.quadratic_phases()
 def rad(g):return (chi_two(g),*ph[tuple(x%16 for x in g)][:2])
 ref=reference_cochains()
 _,sol=global_patterns(ref)
 base,=[x for x in sol if x>>21==pair_mask(2,15)]
 print('A243 forced characters',[squareclass((base>>(7*j))&127) for j in range(5)])
 gen=[(0,0,0,0,0),(0,0,0,0,0),(0,4,4,0,0),(0,0,0,4,0),(0,0,0,1,12)]
 # lift R8 + 4 e1 chi2 with Y0,Y4 known modulo 16
 def p32(g):
    a=ref[g]
    return (a[0],(a[1]+16*chars(g)[3])%32,(a[2]+16*chi_two(g))%32)
 vals={ONE:((0,)*(3 if pure else 5),0)}
 rows=set()
 for g in ref:
    v,z=vals[g]
    action=dual(g,16)
    assert all((action[i][3]-(g[0]*g[3]-g[1]*g[2])*(i==3))%4==0 for i in range(5))
    if pure:
        D=dual(g,64)
        T=tuple(tuple((x-y)%64 for x,y in zip(row,R)) for row,R in zip(matmul(PROJECTIONS[:3],D,64),PROJECTIONS))
        assert all(x%8==0 for row in T for x in row)
        assert tuple(row[3]//8%2 for row in T)==(0,chars(g)[3],chars(g)[0]^chars(g)[1]^chars(g)[3])
    for j,h in enumerate(GEN):
        gh=elliptic_product(g,h,32)
        q=tuple((x+dot(row,gen[j]))%16 for x,row in zip(v,action))
        if pure:
            q=tuple((x+y+dot(row,gen[j]))%64 for x,y,row in zip(v,p32(h),T))
            assert tuple(x%32 for x in q)==p32(gh)
        e=z^(1<<j)
        for k,(x,y) in enumerate((x,y) for x in range(4) for y in range(x,4)):
            e^=(chars(g)[x]*chars(h)[y])<<(5+k)
        for k,(a,b,c,d) in enumerate(zip(rad(g),rad(h),rad(gh),(2,8,8))):
            u=a+ir.determinant(g)*b-c
            assert u%d==0
            e^=(u//d%2)<<(15+k)
        if gh not in vals:vals[gh]=q,e
        w,f=vals[gh]
        assert all((x-y)%8==0 for x,y in zip(q,w))
        n=64 if pure else 16
        rows.add((e^f,tuple((x-y)%n//(n//2) for x,y in zip(q,w))))
 print('defect rows',len(rows))
 for j in range(3 if pure else 5):
    eq=[r|(v[j]<<18) for r,v in rows]
    try:
        b=binary_rref(eq,18)
        print('coordinate',j,'rank',len(b),'first',min(binary_solutions(b,18),key=lambda x:((x&32736).bit_count(),x)))
    except (AssertionError,StopIteration):print('inconsistent',j)
 return vals,rows,ref

def certificate():
 vals,rows,ref=run()
 masks=(0,98308,0,163844,0)
 assert all(parity(r&m)==c for r,v in rows for c,m in zip(v,masks))
 for i in [1,3]:
    try:binary_rref([(r%32768)|(v[i]<<15) for r,v in rows],15)
    except AssertionError:pass
    else:raise AssertionError('unexpected descent')
 def base16(g):
    v,z=vals[g]
    return tuple((x+8*parity(z&m))%16 for x,m in zip(v,masks))
 return base16,ref

def adjust(ref,Y):
 found=set()
 for g,p in ref.items():
    v=Y(g)
    P=[dot(r,v) for r in PROJECTIONS]
    alpha=(0,chars(g)[3],chi_two(g),chi_two(g),0)
    assert v[0]==0 and v[4]==12*chars(g)[3]
    for i in [3,4]: assert (P[i]-p[i]-16*alpha[i])%32==0
    r=(p[2]+16*alpha[2]-P[2]+v[4]-p[1]-16*alpha[1]-p[0])%32
    assert r%16==0
    found.add((chars(g),r//16))
 assert all(c[2]==v for c,v in found)
 print('middle adjustment',len(found),[m for m in range(16) if all(parity(m&sum(x<<j for j,x in enumerate(c)))==v for c,v in found)])
if __name__=='__main__':
 Y,ref=certificate()
 adjust(ref,Y)
 print('pure mod 64')
 run(True)
