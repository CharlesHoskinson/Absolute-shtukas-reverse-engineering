\\ In K(sqrt(3)) use x=sqrt(1290)+sqrt(3).
L=nfinit(x^4-2586*x^2+1287^2);
a=Mod(x,L.pol);
t=(a+1287/a)/2;
s=a-t;
if(t^2!=1290 || s^2!=3,error("basis"));
b=363+9*t+(162+5*t)*s;
if(b*(363+9*t-(162+5*t)*s)!=3*(93+3*t)^2,error("norm"));
if(nfeltsign(L,b)!=[1,1,1,1],error("real signs"));
f=idealfactor(L,b);
for(i=1,matsize(f)[1],P=f[i,1];print(P[1]," ",f[i,2]," ",if(P[1]==7,nfmodpr(L,t,P),"-")))
if(vecsort(vector(matsize(f)[1],j,[f[j,1][1],f[j,2]]))!=[[3,2],[3,4],[7,1],[47,2]],error("factorization"));
for(i=1,matsize(f)[1],if(f[i,1][1]==7 && nfmodpr(L,t,f[i,1])!=4,error("wrong prime")));
print("Quartic norm and odd support checked.");
