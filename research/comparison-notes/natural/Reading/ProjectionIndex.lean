import ProjectionIndex
import Formula

namespace ProjectionIndex
Theorem read_determinant. For all m, s, M : Int,
  ⟬m*s-(s*m-M)⟭ = ⟬M⟭.
Proof. By [(intros; ring)].

Theorem read_embedding. For all m, s, M, x, y : Real,
  ⟬(m+x)*(s*(m+y)-M)-(m+y)*(s*(m+x)-M)⟭ = ⟬M*(y-x)⟭.
Proof. By [(intros; ring)].

Theorem read_hadamard. For all a, b, c, d : Real,
  ⟬(a*d-b*c) ^ 2⟭ ≤ ⟬(a ^ 2+b ^ 2)*(c ^ 2+d ^ 2)⟭.
Proof. By [exact @«hadamard»].

Theorem read_tail. For all h, c, y, loss : Real,
  if 0 ≤ h, then
  if 0 ≤ c, then
  if ⟬1+h⟭ ≤ ⟬y⟭, then
  if ⟬y*loss⟭ ≤ ⟬c*h⟭,
  then loss ≤ c.
Proof. By [exact @«tail»].

end ProjectionIndex
