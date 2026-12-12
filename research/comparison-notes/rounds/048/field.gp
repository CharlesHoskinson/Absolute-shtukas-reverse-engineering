default(parisizemax,1800000000);
default(nbthreads,1);
P=polredbest(polcompositum(polcompositum(x^2+1,x^2-1290)[1],x^2-25585)[1]);
nf=nfinit(P);
tt=varhigher("tt");
ii=nfroots(nf,tt^2+1)[1];rr=nfroots(nf,tt^2-1290)[1];ss=nfroots(nf,tt^2-25585)[1];
rad=[2,4*rr/215,1+ss/215,ss/215];
{
doone(m)=
 my(d=prod(j=1,4,if(bittest(m,j-1),rad[j],1)),pp,rrr,b,S,U,uu,v,W,Y);
 d=d*denominator(lift(d))^2;
 pp=subst(polredbest(rnfequation(nf,tt^2-d)),tt,x);
 print("field ",m," ",pp);
 b=bnfinit(pp,1);
 print("class ",m," ",b.cyc," ",gettime());
 S=concat([idealprimedec(b,p)|p<-[2,3,5,7,17,43,89]]);
 U=bnfunits(b,S)[1];
 print("units ",m," ",#U," ",gettime());
 v=[nfroots(b,tt^2+1)[1],nfroots(b,tt^2-1290)[1],nfroots(b,tt^2-25585)[1]];
 rrr=prod(j=1,4,if(bittest(m,j-1),[2,4*v[2]/215,1+v[3]/215,v[3]/215][j],1));
 v=concat(v,[nfroots(b,tt^2-rrr)[1]]);
 W=Mat(vector(16,j,nfalgtobasis(b,prod(i=1,4,if(bittest(j-1,i-1),v[i],1)))))^-1;
 Y=Set(concat([Vec(u[,1])|u<-U]));
 for(j=1,#Y,print("base ",j," ",Vec(W*nfalgtobasis(b,Y[j]))));
 for(j=1,#U,uu=U[j];print("col ",m," ",j," ",vector(matsize(uu)[1],k,[setsearch(Y,uu[k,1]),uu[k,2]%256])));
 print("done ",m," ",gettime());
}
