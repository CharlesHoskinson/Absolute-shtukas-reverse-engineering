from words import *
sys.path.insert(0,str(base/'048'))
import bridge as b
def sigma(x,name):
 for j in reversed(name):x=b.image(x,'SUACD'.index(j))
 return x
names=dict(zip('STACD012345',['S','SU','A','C','D','UUD','SU','UU','UU','UU','SUD']))
def calc():
 X=b.alpha();q=b.marked()
 for name in dict.fromkeys(names.values()):
    j=next(k for k in names if names[k]==name)
    x=gens[j]
    e=1 if h.det(x[0],4)==1 else -1
    V=sigma(X,name)/X**e
    for p,u in zip(powers(x),q):
        if p:V/=u**p
    Z=V.sqrt().sqrt()
    assert Z**4==V
    print('factor',name,powers(x),len(str(Z)),flush=True)
    yield name,Z
def encode(x):
 if isinstance(x,tuple):return [encode(x[0]),encode(x[1]),x[2]]
 return str(x)
def decode(x):
 if isinstance(x,list):return decode(x[0]),decode(x[1]),x[2]
 return b.K(x).x
def readf():
 return {k:b.K(decode(x)) for k,x in b.json.loads((base/'049/factors.json').read_text()).items()}
if __name__=='__main__':
 data=b.json.dumps({name:encode(x.x) for name,x in calc()},sort_keys=True)
 path=base/'049/factors.json'
 if '--emit' in sys.argv:path.write_text(data+'\n')
 assert path.read_text()==data+'\n'
