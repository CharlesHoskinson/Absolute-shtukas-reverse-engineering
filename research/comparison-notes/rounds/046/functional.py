from itertools import combinations,product
from pathlib import Path
p=Path(__file__).resolve().parent
lines=(p/'inflate.txt').read_text().splitlines()
def read(x):return sum(int(c)<<i for i,c in enumerate(x))
def bits(v):return format(v,'015b')[::-1]
def dot(a,b):return (a&b).bit_count()%2
def cup(a,b):
 return sum(int(((i in a and j in b)!=(j in a and i in b)))<<k for k,(i,j) in enumerate(list(combinations('STACD',2))[1:],5))
rows=[(read(t[1]),int(t[2])//2) for t in map(str.split,lines) if t[0]=='basis']
conditions=[read(t.split()[-1]) for t in lines if t.startswith('condition')]
values=list(map(int,(p/'norms.txt').read_text().splitlines()[-1].split('[')[1][:-1].split(', ')))
assert all(v%2==0 for v in values)
rows+=list(zip([cup('A','STC'),cup('T','AD'),cup('AD','STCA')],[v//2 for v in values]))
span={0}
for k,v in rows:
 print(bits(k),v)
 assert k not in span
 span|={x^k for x in span}
assert span=={k for k in range(32768) if not any(dot(k,x) for x in conditions)}
sol=[x for x in range(32768) if all(dot(x,k)==v for k,v in rows)]
print('span',len(span),'duals',len(sol))
for x in sol:
 if x.bit_count()==min(map(int.bit_count,sol)):print('shortest',bits(x))
assert min(sol,key=int.bit_count)==read('000000101101001')
assert len(span)==1024 and len(sol)==32
