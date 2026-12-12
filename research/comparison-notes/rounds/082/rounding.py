from check import direct, restricted
def rounded(n,e):
    return (2*n+e-1)//(2*e)
count=0
for e in range(2,26):
 u=e
 while u%2==0:u//=2
 for coeff in (0,1,[1,1,1][:e]):
  for j in range(6):
   total=0
   for m,rank in enumerate(direct(2,e,coeff,j)):
    if m>u:break
    total+=rounded(2**j*m,e)
    assert total==rank
    assert abs(2*e*rank-2**j*m*(m+1))<=m*e
    count+=1
assert [restricted(2,4,c,5,2) for c in [0,1]]==[16,21]
assert [3*restricted(2,3,0,j,1)-2**j for j in range(64)]==[-1,1]*32
print(count,'rounded prefix ranks. Two collision controls and period two checked.')
