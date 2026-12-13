import VertexFrame
import Formula

namespace VertexFrame

Theorem read_frame. ⟬∀ {R : Type*} [CommRing R]
    (a b c z : R),
    (z-a) * (c-b) - (z-b) * (c-a) = (b-a) * (c-z)⟭ is true.
Proof. By [exact @«frame»].

Theorem read_interior. ⟬∀ {R : Type*} [CommRing R]
    (f t w : R),
    (f-t) ^ 2 + w - t * (1-t) - (f-t) * (1-2 * t) = w - f * (1-f)⟭ is true.
Proof. By [exact @«interior»].

Theorem read_critical. ⟬∀ {R : Type*} [CommRing R]
    (b y r : R) (_h : r * (b-y) ^ 2 = 1-y ^ 2),
    ((1+r) * y-r * b) ^ 2 = 1+(1-b ^ 2) * r⟭ is true.
Proof. By [exact @«critical»].

Theorem read_cyclic. ⟬∀ {R : Type*} [CommRing R]
    (f t w : R),
    t * (1-t)+(f-t) ^ 2+w-2 * t * (1-f) = f ^ 2+w-t⟭ is true.
Proof. By [exact @«cyclic»].

end VertexFrame
