from system47 import *
def direct(p):
 P,Q=start(p)
 Z,edges=graph(p)
 H=[(31,0,0,1),(1,2,0,1),(5,0,0,1),(1,0,4,1),(1,0,0,5),(1,0,2,1)]
 idx={z:j for j,z in enumerate(Z)}
 L={0:(P,Q)};todo=[0];X={}
 for j in todo:
    g,k,z=info(*L[j],p)
    assert z==Z[j]
    X[j]=coord(g,k)
    for h,m in enumerate(H):
        e=idx[move(z,h,p)]
        if e not in L:
            L[e]=E.change(*L[j],m)
            todo.append(e)
 assert len(X)==128
 actions=json.loads((here/'actions.txt').read_text().splitlines()[-1])
 for j,z in enumerate(Z):
    for h,(M,C) in enumerate(actions):
        e=idx[move(z,h,p)]
        assert np.array_equal(X[j]@M%4,X[e]),(j,h,e,X[j],X[e])
 print('point arithmetic',p,'frames',len(L),'edges',6*len(L))
if __name__=='__main__':
 for p in [2857,3329,5281]:direct(p)
