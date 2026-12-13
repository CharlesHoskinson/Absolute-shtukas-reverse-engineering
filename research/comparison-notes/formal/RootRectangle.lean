import Mathlib.Algebra.Field.Subfield.Basic
import Mathlib.Tactic.Ring

namespace RootRectangle
variable {F : Type*} [Field F] (K : Subfield F)

def strip (x y z : F) : Prop :=
  (y ∈ K ∧ z ∈ K) ∨ (x ∈ K ∧ z - x*y ∈ K)

theorem vertical {x y z w : F} (h : strip K x y z) (j : strip K x y w) :
    z - w ∈ K := by
  rcases h with ⟨hy,hz⟩ | ⟨hx,hz⟩ <;> rcases j with ⟨hy',hw⟩ | ⟨hx',hw⟩
  · exact K.sub_mem hz hw
  · have r := K.add_mem hw (K.mul_mem hx' hy)
    rw [sub_add_cancel] at r
    exact K.sub_mem hz r
  · have r := K.add_mem hz (K.mul_mem hx hy')
    rw [sub_add_cancel] at r
    exact K.sub_mem r hw
  · simpa only [sub_sub_sub_cancel_right] using K.sub_mem hz hw

theorem rectangle {x y z a b u v : F} (ha : a ≠ 0) (hb : b ≠ 0)
    (o : strip K x y z)
    (p : strip K (x+a) y (z-a*v))
    (q : strip K x (y+b) (z+(x+u)*b))
    (r : strip K (x+a) (y+b) (z-a*v+(x+a+u)*b))
    (s : strip K (x+a) (y+b) (z+(x+u)*b-a*v)) :
    a ∈ K ∧ b ∈ K ∧ y+v ∈ K ∧ x+u ∈ K := by
  have ab : a*b ∈ K := by
    convert vertical K r s using 1
    ring
  have either : a ∈ K ∨ b ∈ K := by
    rcases o with ⟨hy,_⟩ | ⟨hx,_⟩
    · rcases q with ⟨h,_⟩ | ⟨hx,_⟩
      · right; simpa using K.sub_mem h hy
      rcases r with ⟨h,_⟩ | ⟨h,_⟩
      · right; simpa using K.sub_mem h hy
      · left; simpa using K.sub_mem h hx
    · rcases p with ⟨hy,_⟩ | ⟨h,_⟩
      · rcases r with ⟨h,_⟩ | ⟨h,_⟩
        · right; simpa using K.sub_mem h hy
        · left; simpa using K.sub_mem h hx
      · left; simpa using K.sub_mem h hx
  have ak : a ∈ K := either.elim id fun bk => by
    simpa [hb] using K.div_mem ab bk
  have bk : b ∈ K := by
    simpa [mul_comm a b, ha] using K.div_mem ab ak
  refine ⟨ak,bk,?_,?_⟩
  · have t : (y+v)*a ∈ K := by
      by_cases h : y ∈ K
      · have m : z ∈ K := by
          rcases o with l | l
          · exact l.2
          · simpa using K.add_mem l.2 (K.mul_mem l.1 h)
        have n : z-a*v ∈ K := by
          rcases p with l | l
          · exact l.2
          · simpa using K.add_mem l.2 (K.mul_mem l.1 h)
        convert K.add_mem (K.mul_mem h ak) (K.sub_mem m n) using 1
        ring
      · have m := o.resolve_left (fun l => h l.1)
        have n := p.resolve_left (fun l => h l.1)
        convert K.sub_mem m.2 n.2 using 1
        ring
    simpa [ha] using K.div_mem t ak
  · have t : (x+u)*b ∈ K := by
      by_cases h : x ∈ K
      · have m : z-x*y ∈ K := by
          rcases o with l | l
          · exact K.sub_mem l.2 (K.mul_mem h l.1)
          · exact l.2
        have n : z+(x+u)*b-x*(y+b) ∈ K := by
          rcases q with l | l
          · exact K.sub_mem l.2 (K.mul_mem h l.1)
          · exact l.2
        convert K.add_mem (K.sub_mem n m) (K.mul_mem h bk) using 1
        ring
      · have m := o.resolve_right (fun l => h l.1)
        have n := q.resolve_right (fun l => h l.1)
        simpa using K.sub_mem n.2 m.2
    simpa [hb] using K.div_mem t bk

end RootRectangle
#print axioms RootRectangle.vertical
#print axioms RootRectangle.rectangle
