from system47 import *
from itertools import product,combinations
from ast import literal_eval
def rank(rows):
 P={}
 for v in rows:
    while v:
        j=v.bit_length()-1
        if j not in P:P[j]=v;break
        v^=P[j]
 return len(P)
def times(g,h):
 a,b,c,d=g;e,f,u,v=h
 return tuple(j%8 for j in (a*e+b*u,a*f+b*v,c*e+d*u,c*f+d*v))
def rows():
 G={}
 for k,e,i,j,l in product(range(4),range(2),range(2),range(2),range(2)):
    g=( ((-1)**e+4*i)%8,2*k,4*j,1+4*l )
    G[g]=(k,e,((e+k)%2,k%2,i,j,l))
 def factor(g,h):
    k,e,x=G[g];l,f,y=G[h]
    m,u,z=G[times(g,h)]
    q=k+(-1)**e*l
    assert q%4==m and u==(e+f)%2 and all((a+b)%2==c for a,b,c in zip(x,y,z))
    return sum((v%2)<<i for i,v in enumerate([a*b for a,b in zip(x,y)]+[x[i]*y[j] for i,j in list(combinations(range(5),2))[1:]]+[q//4]))
 for line in (here.parent/'046/inflate.txt').read_text().splitlines():
    if not line.startswith('condition'):continue
    _,p,j,raw=line.split(' ',3)
    F,I=literal_eval(raw.rsplit(' ',1)[0].replace(') (','),('))
    if p=='0':v=factor(F,F)
    else:
        v=factor(F,I);t=(1,0,0,1)
        for _ in range(int(p)):v^=factor(t,I);t=times(t,I)
        assert times(t,F)==times(F,I)
        v^=factor(t,F)
    print(p,j,format(v,'015b')[::-1])
    yield v
if __name__=='__main__':print('rank',rank(rows()))
