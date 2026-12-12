from span import *
ids=[1,5,6,9,11,12,13]
L,key=get(ids)
U,b=edges(L,data())
x=linear(U,b)
assert x is not None
for j in ids:
 cols,M=loadfield(j,tmp/'fields')
 order=x[np.array([k==j for k,f in key])]
 exp=(order@M)%4
 field=(tmp/'fields'/f'{j}.out').read_text().splitlines()[0].split(' ',2)[2]
 print(j,len(cols),np.count_nonzero(exp),max(len(str(v.numerator)) for row in cols for v in row),flush=True)
 def term(row):return '['+','.join(map(str,row))+']'
 with (tmp/f'{j}.gp').open('w') as out:
    print('pp='+field+';m='+str(j)+';',file=out)
    print('V=['+','.join('['+term(row)+','+str(e)+']' for row,e in zip(cols,exp) if e)+'];',file=out)
    print('go(m,pp,V)',file=out)
