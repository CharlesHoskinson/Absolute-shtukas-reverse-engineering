from lift import *
sys.path.insert(0,str(root/"brox/37858588/computations/CP-IR02"))
import check_quadratic as ir
def solve(i,Y,ref,ph):
 def rad(g):return (chi_two(g),*ph[tuple(x%16 for x in g)][:2])
 def low(g):return ph[tuple(x%16 for x in g)][i//2]+4*chi_two(g)
 def rem(g):return (Y(g)[i]-low(g))%16
 vals={ONE:(0,0)}
 eq=set()
 for g in ref:
    v,z=vals[g]
    chi=ir.determinant(g)
    row=dual(g,32)[i]
    assert (row[i]-chi)%4==0 and (8*row[2]+4*(row[3]-chi*(i==3)))%32==16*chars(g)[3]*(i==3)
    for j,h in enumerate(GEN):
        gh=elliptic_product(g,h,32)
        W=list(Y(h))
        W[2]=(W[2]+8*chi_two(h))%16
        q=(v+dot(row,W)-chi*low(h))%32
        assert q%16==rem(gh)
        e=z^(1<<j)
        for k,(x,y) in enumerate((x,y) for x in range(4) for y in range(x,4)):
            e^=(chars(g)[x]*chars(h)[y])<<(5+k)
        for k,(a,b,c,d) in enumerate(zip(rad(g),rad(h),rad(gh),(2,8,8))):
            u=a+ir.determinant(g)*b-c
            assert u%d==0
            e^=(u//d%2)<<(15+k)
        for k,(x,y) in enumerate(zip(elliptic_product(g,h,64),gh)):
            e^=((x-y)//32%2)<<(18+k)
        if gh not in vals:vals[gh]=q,e
        w,f=vals[gh]
        eq.add((e^f)|(((w-q)%32)<<18))
 b=binary_rref(eq,22)
 m=1114116 if i==1 else 0
 assert all(parity(r&m)==r>>22 for r in eq)
 print('odd solution',min(binary_solutions(b,22),key=lambda x:((x&32736).bit_count(),x)))
 return {g:(v+16*parity(z&m))%32 for g,(v,z) in vals.items()}
if __name__=='__main__':
 Y,ref=certificate()
 ph=ir.quadratic_phases()
 for i in (1,3):solve(i,Y,ref,ph)
