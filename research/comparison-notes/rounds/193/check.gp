\\ Orders in the ordinary ray class group, with no infinite part.
eltord(R,a)={
 my(v=bnrisprincipal(R,a,0),c=R.cyc);
 lcm(vector(#c,i,c[i]/gcd(c[i],v[i])))
}
probe(p,m)={
 my(d=core(p^(2*m)-1),K=bnfinit(x^2-d,1),a=valuation(K.no,p),l=m-(p==3 && m==2),s0=l+(p==2));
 my(z=Mod(1+p*x,x^2-d)/Mod(1-p*x,x^2-d),w=if(p==2,1+2*x,1+p));
 if(!bnfcertify(K),error("class certificate"));
 for(s=2,s0+a+2,
   my(R=bnrinit(K,p^s),v=valuation(R.no,p),k=min(s-1-(p==2),l-1));
   my(o=eltord(R,z),b=eltord(R,w),j=valuation(R.cyc[1],p));
   if(o!=p^k || b!=p^(s-1) || v!=a+s-1+k,error("kernel discrepancy ",p," ",m," ",s," ",o," ",b," ",v));
   print(p," ",m," ",a," ",s," ",o," ",b," ",v," ",j);
 );
}
forprime(p=2,11,for(m=2,6,probe(p,m)))
probe(3,7)
probe(3,13)
probe(3,15)
witness()={
 my(K=bnfinit(x^2-1195742,1),J=idealhnf(K,461,x+193),b=81413-75*x);
 if(!bnfcertify(K) || K.no!=114,error("class certificate"));
 if(idealpow(K,J,3)!=idealhnf(K,b),error("principal cube"));
 if(3*bnfisprincipal(K,J,0)[1]%114 || bnfisprincipal(K,J,0)[1]%114==0,error("class order"));
 for(s=7,8,
    my(R=bnrinit(K,3^s),f=select(i->i>0,apply(i->valuation(i,3),R.cyc)));
    if(f!=[7,s-1],error("invariant factors"));
    if(valuation(eltord(R,b),3)!=6,error("cube image"));
    if(eltord(R,Mod(b,x^2-1195742)/subst(b,x,-x))!=3^6,error("norm-one cube"));
    if(valuation(eltord(R,J),3)!=7,error("lift order"));
 );
}
witness()
lowtest(m)={
 my(d=core(3^(2*m)-1),K=bnfinit(x^2-d,1),a=valuation(K.no,3),J=idealred(K,idealpow(K,K.gen[1],K.cyc[1]/3^a)),b=lift(nfbasistoalg(K,bnfisprincipal(K,idealpow(K,J,3^a))[2])));
 if(a!=1 || valuation(K.cyc[1],3)!=a,error("class input"));
 if(idealnorm(K,J)%3==0,error("not coprime"));
 my(r=Mod(b,x^2-d)/subst(b,x,-x),v=nfalgtobasis(K,r^8-1),low=valuation(content(v),3)==1);
 if(low!=(m!=21),error("unexpected sign"));
 if(low!=(valuation(bnrinit(K,3^m).cyc[1],3)==m),error("level two criterion"));
}
for(i=1,4,lowtest([7,13,15,21][i]))
opposite()={
 my(d=558260148630165098,K=nfinit(x^2-d),J=idealhnf(K,93282058,x+50906718),b=-4207815952719536+5631686*x);
 if(idealnorm(K,J)!=93282058 || idealpow(K,J,3)!=idealhnf(K,b),error("second cube"));
 if(!issquarefree(d) || 3^42-1!=d*14^2,error("field"));
 my(r=Mod(b,x^2-d)/subst(b,x,-x));
 if(valuation(content(nfalgtobasis(K,r^8-1)),3)<2,error("second residue"));
}
opposite()
quit
