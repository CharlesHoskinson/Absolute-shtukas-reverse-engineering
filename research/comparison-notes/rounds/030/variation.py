from binary import *
for p in (0,3,7,43):
 print('p',p)
 for G,K,frame,r,o in variants(p,(-1,1)):
    if not allowed(p,G,K):continue
    a=relation(p,G,K)
    print('start',frame,r,o,K.tolist(),a)
    for i in range(3):
        L=K.copy()
        L[0,i]+= (2 if i==0 else 8)
        print('F',i,relation(p,G,L)^a)
    if p:
        for i in range(3):
            L=K.copy()
            L[1,i]+= (2 if i==0 else 8)
            print('I',i,relation(p,G,L)^a)
    break
