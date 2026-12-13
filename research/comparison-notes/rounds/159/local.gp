\\ Optional direct local check in the full field. No class group computation.
p=polresultant(215*y^4-96,((x-y)^2-2*y^2)^2-4*(y^4-1),y);
if(!polisirreducible(p),error("degree"));
n=nfinit(polredbest(p));
u=Mod(nfisincl(x^4-96/215,n,1),n.pol);
Z=varhigher("Z");
a=nfroots(n,Z^2-1-u^2)[1];
c=nfroots(n,Z^2+1-u^2)[1];
if(a^2!=1+u^2 || c^2!=u^2-1,error("field"));
test(t)={
  my(F=idealfactor(n,t));
  for(i=1,matsize(F)[1],if(F[i,2]%2,error("odd divisor")));
  forprime(l=2,43,
    if(153510%l==0,
      my(V=idealprimedec(n,l));
      for(j=1,#V,
        my(P=V[j],uniformizer=nfbasistoalg(n,P[2]));
        if(l==2,
          if(!nfislocalpower(n,P,t,2),error("dyadic")),
          if(nfhilbert(n,t,uniformizer,P)!=if(l==5,-1,1),error("odd ",l))
        );
        if(l==5&&P[4]!=1,error("inertia"))
      )
    )
  )
};
run()={
  test(-5*(6+11*u^2+2*a));
  test(-5*(6+11*u^2-2*a));
  print("Both conjugates checked in the degree-16 field.")
};
iferr(run(),E,print(E);quit(1));
quit
