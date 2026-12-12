default(parisizemax,500000000);
tt=varhigher("tt");
{
check(m,pp,row)=
 my(n=nfinit(pp),v,rrr,W,Y,dd,T=1);
 if(poldegree(pp)!=16 || !polisirreducible(pp),error("degree"));
 v=[nfroots(n,tt^2+1)[1],nfroots(n,tt^2-1290)[1],nfroots(n,tt^2-25585)[1]];
 rrr=prod(j=1,4,if(bittest(m,j-1),[2,4*v[2]/215,1+v[3]/215,v[3]/215][j],1));
 v=concat(v,[nfroots(n,tt^2-rrr)[1]]);
 W=Mat(vector(16,j,nfalgtobasis(n,prod(i=1,4,if(bittest(j-1,i-1),v[i],1)))));
 if(matdet(W)==0,error("basis"));
 Y=W*row~;
 dd=idealfactor(n,Y);
 for(j=1,matsize(dd)[1],
   if(!isprime(dd[j,1][1]),error("prime"));
   if(dd[j,2]%4 && !setsearch([2,3,5,7,17,43,89],dd[j,1][1]),error("outside S"));
   T=idealmul(n,T,idealpow(n,dd[j,1],dd[j,2]));
 );
 if(idealhnf(n,T)!=idealhnf(n,Y),error("ideal"));
 print("verified ",m," ",vector(matsize(dd)[1],j,[dd[j,1][1],dd[j,2]]));
}
