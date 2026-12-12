from padic import *
def miller(t,j):
 m=t.mono;times=t.prodall;div=t.quot;pw=t.powm
 def theta(x):
    v,l=x
    n=int(v//2)
    y=(v-2*n,l)
    u=t.unit(0) if y[0] else t.addm(m(1),t.neg(y))
    assert u
    return times(u,pw(t.neg(y),-n),(Q(-n*(n-1)),Q(0)))
 def J(T,Z):
    k=int(4*T[0])
    assert 4*T[0]==k
    z=pw(Z,-8)
    return div(times(pw(Z,-k),theta(times(T,z))),times(theta(T),theta(z)))
 def point(a,c):return Q(c,32),Q(t.N*a,64)
 a,b,c,d=h.PLACES[t.p][1]
 X=point(a+2*j*b,c+2*j*d);Y=point(b,d)
 P=pw(X,8);Q0=pw(Y,8);V=times(P,Q0)
 scale=m(4) if t.e==1 else (Q(-1),m(Q(-1,4))[1])
 H=t.root(scale)
 x,y,z,w=J(Q0,X),J(V,X),J(P,Y),J(V,Y)
 return [pw(times(x,H),-1),div(z,w),div(y,x),times(z,H)]
def local(index,coeff,X,qs,n):
 place,(g,k)=L[index];p,j=map(int,place.split())
 t=h.Place(p)
 _,(v,u),off=t.basis(j)
 assert h.mat(p,v,u)==g if not j else h.mul(h.mul(h.inv(h.A,512),h.mat(p,v,u),512),h.A,512)==g
 frame=embedding(t,j,n)
 alpha=evaluate(X,frame)
 Z=evaluate(coeff[names[str(index)]],frame)
 M=miller(t,j)
 pw=t.powm;div=t.quot;times=t.prodall
 rad=[t.rad(2,8,off[0]),times(pw(t.mono(Q(96,215)),Q(-1,32)),t.unity(32,off[1])),t.rad(Q(119,215),32,off[2]),*[t.rad(a,4) for a in [3,5,7]]]
 for l,(x,d) in enumerate(zip(rad,[8,32,32,4,4,4])):
    assert t.eq(t.act(x,v,u),times(x,t.unity(d,int(k[l])))),(p,j,l,k[l],off)
 R=[pw(x,2) for x in M]+[rad[0],div(rad[1],M[2]),div(rad[2],M[1]),*rad[3:]]
 for l,(y,q) in enumerate(zip(R,qs)):
    assert t.eq(pw(y,4),evaluate(q,frame)),(p,j,l,pw(y,4),evaluate(q,frame))
 for x,e in zip(R,powers((g,k))):Z=times(Z,pw(x,e))
 root=pw(alpha,Q(1,4))
 e=1 if h.det(g,4)==1 else -1
 r=div(t.act(root,v,u),times(pw(root,e),Z))
 result=next(l for l in range(4) if t.eq(r,t.unity(4,l)))
 return result,tuple(map(str,alpha)),tuple(map(str,Z))
if __name__=='__main__':
 coeff=readf();qs=b.marked();X=b.alpha()
 vals=[]
 for index in range(6):
    y=local(index,coeff,X,qs,20)
    assert y==local(index,coeff,X,qs,35)
    print(index,L[index][0],y,flush=True)
    vals.append(y[0])
 rows=(base/'049/product.txt').read_text().splitlines()[-10:]
 products=[ast.literal_eval(line.split(' ',2)[2]) for line in rows]
 assert len(set(map(str,products)))==1 and len(products)==10
 gamma,corrected,weights=products[0]
 shift=sum(x*y for x,y in zip(vals,weights))%4
 result=(corrected+shift)%4
 assert vals==[0,1,2,0,0,1] and result==3
 assert all((corrected+shift+2*w)%4==1 for w in weights)
 print('local sum',shift,'uncorrected',(gamma+shift)%4,'corrected',result)
 print('delta',(2+2*result)%8//4,'epsilon',1-(2+2*result)%8//4)
