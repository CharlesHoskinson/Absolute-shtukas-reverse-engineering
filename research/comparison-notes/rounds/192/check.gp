\\ Finite ray checks at two depths. The proof of stabilization is separate.
test(p,m)={
 my(d=core(p^(2*m)-1),K=bnfinit(x^2-d,1),D=K.disc,h=K.no,s=m+valuation(h,p)+5);
 my(expected=valuation(h,p)+m-1-(p==3 && m==2),B,t);
 if(!bnfcertify(K),error("class group not certified"));
 for(r=s,s+1,
    B=bnrinit(K,p^r);
    t=valuation(B.no,p)-valuation(B.cyc[1],p);
    if(t!=expected,error("ray discrepancy ",p," ",m," ",r));
 );
 print(p," ",m," ",d," ",D," ",h," ",t);
}
forprime(p=2,11,for(m=2,6,test(p,m)))
quit
