# Projective reconstruction tests

In [the nonprincipal example](../085/Quadratic.md) use n,m squarefree and prime to 30. The common ideal G=(2,1+√−5) has norm two and G²=(2). For a=4n³ and b=1+√−5 the projective row uses Y=O and X=nG. For two points, u=n/m and T=(u−1)X′=(n−m)G is nonprincipal. The ideal D=(4(n³−m³))/G has norm 8(n³−m³)². The norm identity D/T³ and reconstruction of t′ run over all 2850 pairs in [check.py](check.py). We also check rational examples where the same quotient can involve negative z. Synthetic scalar tests exercise all three stopping cases without claiming every parameter list comes from a triple.

Why the class test matters. In this same ring compare (2,1,3) and (1,1,2) for k=2. The powered ideals are G² and O², and both have Y=I_b=O. But 2 cannot be a square in the field. Otherwise the square root generates G by unique factorization of fractional ideals, contradicting nonprincipality. Merging those two rows would invalidate reconstruction.
