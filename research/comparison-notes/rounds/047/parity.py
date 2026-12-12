from actions import *
def test(g,k,m):
 x=tuple(g),np.array(k)
 assert not np.any((x[1]-sec(x[0]))%[2,8,8,1,1,1])
 y=one,np.zeros(6,dtype=int);v=0
 for _ in range(m):
    v+=obstruction(y,x)
    y=prod(y,x)
 assert red(y[0],8)==one
 return int(v-ref(y))%2
if __name__=='__main__':
 rows=[]
 for p,g,k,m,u,z0 in json.loads(Path(__file__).with_name('powers.json').read_text()):
    v=test(g,k,m)
    for j,step in enumerate([4,16,16,2,2,2]):
        assert test(g,np.array(k)+step*np.eye(6,dtype=int)[j],m)==v
    for j in range(4):
        assert test(tuple(a+64*int(i==j) for i,a in enumerate(g)),k,m)==v
    rows.append((u,v^z0))
    print(p,m,hex(u),v^z0)
 sols=[x for x in range(65536) if all((x&u).bit_count()%2==v for u,v in rows)]
 print('solutions',len(sols),'shortest',list(map(hex,sorted(sols,key=int.bit_count)[:5])))
 assert len(sols)==128
 assert 11 in sols
 basis=[int(t.split()[1],16) for t in Path(__file__).with_name('baseclasses.txt').read_text().splitlines()[:-1]]
 predicted={11}
 for v in basis:predicted|={v^x for x in predicted}
 assert predicted==set(sols)
