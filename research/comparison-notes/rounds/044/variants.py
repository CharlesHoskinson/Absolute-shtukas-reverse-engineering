from read import *
for p in (0,2):
 G,_,_=data(p)
 M=np.vstack([sym(g,512)-I for g in G])
 seen={}
 for _,K,fr,r,o in variants(p,(-1,1)):
    if fr: continue
    if not all(not np.any((k[:3]-V[lowg(g)][1])%steps) for g,k in zip(G,K)):continue
    for a,b in it.product((0,4),repeat=2):
        U=(K+np.array([det(g,64)-1 for g in G])[:,None]*np.array([0,a,b,0,0,0]))%32
        rhs=2*np.concatenate([z(g,k) for g,k in zip(G,U)])
        if p==2:rhs[4::5]-=8*r*np.array([0,1,2,0])
        w=solve_many(M,rhs[:,None],64)[:,0]
        q3=np.array([(L3(g,k)-((sym(g,512)-I)[3]@w)//2)%64 for g,k in zip(G,U)])//32
        ans=tuple(int(np.array(rec(p,Q(t)))@q3%2) for t in (-1,2,30))
        seen.setdefault(ans,[]).append((r,o[0],o[1]+a,o[2]+b))
 for k,vs in seen.items(): print(p,k,len(vs),vs[:6])
 if p==2:assert {k[-1] for k in seen}=={0} and sum(map(len,seen.values()))==32
