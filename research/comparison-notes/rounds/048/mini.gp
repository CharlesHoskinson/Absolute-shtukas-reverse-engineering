default(parisizemax,1500000000);
default(realprecision,256);
tt=varhigher("tt");
{
mini(n,B,I)=
 my(J=idealinv(n,I),u,w,T,t);
 J=J*qflll(J,1);
 T=B*J;
 t=qflll(matconcat([real(T);imag(T)]))[,1];
 u=J*t;
 [u,idealmul(n,I,u)];
}
{
go(m,pp,V)=
 my(n=nfinit(pp),v,rrr,W,B,Z,k,ww,Y,dd);
 v=[nfroots(n,tt^2+1)[1],nfroots(n,tt^2-1290)[1],nfroots(n,tt^2-25585)[1]];
 rrr=prod(j=1,4,if(bittest(m,j-1),[2,4*v[2]/215,1+v[3]/215,v[3]/215][j],1));
 v=concat(v,[nfroots(n,tt^2-rrr)[1]]);
 W=Mat(vector(16,j,nfalgtobasis(n,prod(i=1,4,if(bittest(j-1,i-1),v[i],1)))));
 B=Mat(vector(16,j,Col(nfeltembed(n,matid(16)[,j]))));
 Z=vector(#V,j,W*V[j][1]~);
 my(L=List(),CC=List(),I=matid(16),h=0,LL,t0,U);
 for(j=1,matsize(D)[1],if(D[j,2]>=4,listput(L,idealpow(n,D[j,1],D[j,2]\4))));
 while(#L,
   print("reduce ",#L," ",gettime());
   LL=List();
   I=matid(16);h=0;
   for(j=1,#L,
     I=idealmul(n,I,L[j]);h+=logint(idealnorm(n,L[j]),10)+1;
     if(h>=170 || j==#L,
       t0=mini(n,B,I);
       listput(CC,t0[1]);
       if(t0[2]!=matid(16),listput(LL,t0[2]));
       I=matid(16);h=0;
     );
   );
   if(#LL<=1,break);
   L=LL;
 );
 print("multiply ",#CC," ",gettime());
 Y=nffactorback(n,Z);
 U=nffactorback(n,Vec(CC));
 Y=nfeltmul(n,Y,nfeltpow(n,U,4));
 print("size ",logint(vecmax(abs(Y)),10)," ",gettime());
 dd=idealfactor(n,Y);
 for(j=1,matsize(dd)[1],if(dd[j,2]%4 && !setsearch([2,3,5,7,17,43,89],dd[j,1][1]),error("outside S")));
 print("certificate ",m," ",Vec(W^-1*Y));
}
