\\ Finite comparison of least positive traces with the signed construction.
check(p,n,s)={
 my(X=p^n,d=core(X*(X+s)),D=quaddisc(d),u=quadunit(D),T=4*X+2*s);
 if(norm(u)==-1,u=u^2);
 if(trace(u)!=T,
    print(p," ",n," ",s," ",trace(u)," ",T);
    if(n>=5*(p+1),error("large exception"));
 );
}
forprime(p=2,19,for(n=1,if(p==3,22,8),forstep(s=-1,1,2,if(s==1 || n%2,check(p,n,s)))))
quit
