block(N,a,p,j)={
  my(fs=factor(x^N-a)[,1],s=j*valuation(a,p)/N,lo=oo,hi=-1,q=oo);
  for(i=1,#fs,
    my(K=nfinit(fs[i]),pr=idealprimedec(K,p),u=Mod(x,fs[i])^j);
    for(k=1,#pr,
      my(r=idealval(K,K.diff,pr[k])/pr[k].e);
      lo=min(lo,r);hi=max(hi,r));
    for(k=1,#K.zk,q=min(q,valuation(nfelttrace(K,u*K.zk[k]),p))));
  if(q!=floor(s+lo)||q<ceil(s)||q>ceil(s)+valuation(N,p),error("trace cutoff"));
  [q,ceil(s),floor(s+hi)]
};
division(N,a,p)={
  my(X=ellxn(ellinit([0,1]),N),H=X[1]-a*X[2],fs=factor(H)[,1],c=if(p==2,2/3,if(p==3,3/4,0)),cnt=0,mx=0);
  if(!issquare(Mod(a^3+1,if(p==2,8,p)))||valuation(a^3+1,p)>0,error("local point"));
  if(poldegree(H)!=N^2||!poldisc(H),error("degree"));
  for(i=1,#fs,
    my(K=nfinit(fs[i]),pr=idealprimedec(K,p));
    for(k=1,#pr,
      my(e=pr[k].e,d=idealval(K,K.diff,pr[k]));
      if(d/e>valuation(N,p)+c,error("division bound"));
      cnt++;mx=max(mx,d/e)));
  [cnt,mx]
};
run()={
  my(t=0,wild=0,diff=0,parts=0);
  for(N=2,8,for(a=1,12,forprime(p=2,7,for(j=1,N-1,
    my(v=block(N,a,p,j)); t++; wild+=v[1]>v[2];diff+=v[3]>v[1]))));
  print("Trace cutoffs ",t,", above tame cutoff ",wild,", wrong maximum ",diff);
  if(block(4,1,2,1)!=[0,0,1]||block(2,3,2,1)!=[1,0,1],error("negative controls"));
  print("Controls at 2: x^4-1 needs minimum, x^2-3 needs wild correction");
  for(N=2,5,forprime(p=2,7,
    my(mx=0);
    for(a=1,4,my(v=division(N,a*p,p));parts+=v[1];mx=max(mx,v[2]));
    print("N=",N," p=",p," max d/e=",mx)));
  print("Division factors ",parts," over 64 local fibers")
};
iferr(run(),err,print(err);quit(1))
