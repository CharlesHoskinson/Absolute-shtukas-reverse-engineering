# Finite precision on a trace layer

Provisional local deduction from IR56 §6.1, pinned at 894e4a131297e90bf900c44c476149ab7bbdfe2f. The 366 comparisons match the checkpoint. They test orders and generator counts, not exactness of the tower. The two examples in [Quotient](../081/Quotient.md) have identical additive towers at receiving level zero. Their trace-dual indices at level zero already differ since their different exponents differ. The trace pairing uses more information.

Fix a marked trait C and write S for S₀ in the chosen frame of IR56, J for the image of the full coordinate evaluation of [Tower](../081/Tower.md), and P=J∩p^h S. Thus J/P has C-length ℓ_C(h). Let O be the k-th cyclotomic integer ring of rank φ, α the single-layer map in (13), and K its kernel on S⊗O. All tensors here are over Z_p. Define the measured truncation by

    T = α(J⊗O) / α(P⊗O).

This definition does not assume that α kills P. Flatness gives a surjection (J/P)⊗O→T whose kernel is (K∩(J⊗O))/(K∩(P⊗O)). Consequently, writing f for the residue degree,

    0 ≤ ℓ_C(h) − length_Zp(T)/(fφ) ≤ min(ℓ_C(h),(e_C−1)/(p−1)).

This uses the kernel bound of (13) once. Subtracting independent estimates for J and P would lose the sign. Changing the frame preserves both submodules because each is an ideal in the cyclic quotient. No C-action on K is required.

Let t_C and t_B denote these normalized measurements on two traits in Tower, allowing different k and the same precision h. Put E_X=min(ℓ_X(h),(e_X−1)/(p−1)). For relative index r and wild excess w let Δ=rℓ_C(h)−ℓ_B(h). Then

    Δ − r E_C ≤ r t_C − t_B ≤ Δ + E_B,      0≤Δ≤w.

In particular at h=1 the sharp wild example there has t_C=1 and t_B=0 for every choice of layers. At full precision the wild truncation term vanishes. The single-layer errors can remain. No global comparison with height follows.
