\\ Kummer kernel for K=Q(sqrt(1290)), including the dyadic and real tests.
b=bnfinit(x^2-1290);
if(!bnfcertify(b),error("class group or unit certificate"));
S=concat([idealprimedec(b,p)|p<-[2,3,5,7,17,43]]);
s=bnfsunit(b,S);
if(s[5][1]!=1,error("S-class group"));
U=concat([-1,lift(b.fu[1])],s[1]);
if(#U!=10,error("unit rank"));
if(Mod(U[2],b.pol)!=Mod(36-x,b.pol)^2/6 && Mod(U[2],b.pol)!=Mod(36+x,b.pol)^2/6,error("unit squareclass"));
M=matrix(#S,#U,i,j,idealval(b,U[j],S[i]));
L=M;
{
for(i=1,#S,
  P=S[i];
  B=idealstar(b,idealpow(b,P,if(P[1]==2,25,1)),2);
  pi=if(P[3]==1,P[1],x);
  if(idealval(b,pi,P)!=1,error("uniformizer"));
  A=matrix(#B.cyc,#U,j,k,ideallog(b,Mod(U[k],b.pol)*Mod(pi,b.pol)^(-M[i,k]),B)[j]);
  L=matconcat([L;matrix(#B.cyc,#U,j,k,A[j,k]*32/gcd(B.cyc[j],32))])
);
}
negative(u,e)={my(a=polcoef(u,0),c=e*polcoef(u,1));if(a^2>1290*c^2,a<0,c<0)};
L=matconcat([L;matrix(2,#U,i,k,16*negative(U[k],2*i-3))]);
R=matkermod(L,32);
size=32^#U/prod(i=1,#U,matsnf(matconcat([R,32*matid(#U)]))[i]);
if(size!=16*4,error("unexpected kernel before torsion quotient"));
forprime(p=3,43,if(3*5*7*17*43%p==0,print(p," ",apply(n->kronecker(if(n%p,n,n*1290/(p*p)),p),[6,10]))));
print("Certified S-class number one. Local kernel after torsion quotient has order ",size/16,".");
