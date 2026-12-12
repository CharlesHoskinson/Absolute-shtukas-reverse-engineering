default(parisizemax,1500000000);
default(realprecision,256);
tt=varhigher("tt");
{
red(n,b,x)=
 my(D=idealfactor(n,x),I=matid(16),u,w,T,t,J);
 for(j=1,matsize(D)[1],if(D[j,2]>=4,I=idealmul(n,I,idealpow(n,D[j,1],D[j,2]\4))));
 if(I==matid(16) && vecmax(abs(x))<10^120,return(x));
 J=idealinv(n,I);J=J*qflll(J,1);
 w=nfeltembed(n,x);
 T=matdiagonal(vector(8,j,sqrt(sqrt(abs(w[j])))))*b*J;
 t=qflll(matconcat([real(T);imag(T)]))[,1];
 u=J*t;
 nfeltmul(n,x,nfeltpow(n,u,4));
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
 Y=Map();
 for(j=1,#Z,
    dd=idealfactor(n,Z[j]);
    print("chunk ",j," ",matsize(dd)[1]," ",gettime());
    for(l=1,matsize(dd)[1],my(vv=0);mapisdefined(Y,dd[l,1],&vv);mapput(Y,dd[l,1],vv+dd[l,2])));
 dd=Mat(Y);print("unique ",matsize(dd)[1]);
 for(j=1,matsize(dd)[1],if(dd[j,2]%4 && !setsearch([2,3,5,7,17,43,89],dd[j,1][1]),error("outside S")));
 print("outside ok ",gettime());
 write(Str(getenv("TMPDIR"),"/shtuka48/data11.gp"),"D=",dd,";");
}
