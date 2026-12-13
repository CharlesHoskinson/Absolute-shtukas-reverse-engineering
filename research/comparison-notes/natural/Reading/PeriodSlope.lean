import PeriodSlope
import Formula

namespace PeriodSlope

Theorem read_odds. ⟬∀ {R : Type*} [CommRing R] [LinearOrder R] [IsStrictOrderedRing R]
    (a j u v : R) (_ha : 0 < a) (_hj : 0 < j) (_hu : 0 < u) (_hv : 0 < v),
    let t := j + 2 * v;
    let f := t + u;
    let B := f * (a+f);
    let D := t * (a+t+2 * u);
    let W := (u+v) ^ 2;
    let M := D + u ^ 2 + W;
    0 < 2 * B * u * (M+2 * W) + a * (2 * B * D-M ^ 2)⟭ is true.
Proof. By [exact @«odds»].

Theorem read_power. ⟬∀ {R : Type*} [CommRing R] [LinearOrder R] [IsStrictOrderedRing R]
    (a j u v : R) (_ha : 0 < a) (_hj : 0 < j) (_hu : 0 < u) (_hv : 0 < v),
    let t := j + 2 * v;
    let f := t + u;
    let D := t * (a+t+2 * u);
    let W := (u+v) ^ 2;
    let M := D + u ^ 2 + W;
    0 < 2 * f * (D * a+u * (M+2 * W)+t * M)-M ^ 2⟭ is true.
Proof. By [exact @«power»].

end PeriodSlope
