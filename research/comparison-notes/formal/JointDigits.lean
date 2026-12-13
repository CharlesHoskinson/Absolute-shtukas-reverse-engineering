import Mathlib.Tactic.Ring

namespace JointDigits

theorem source (h r u : ℤ) :
    2*(h^2-h*r+r^2)*u - (h+r)*h*r =
      r^2*(2*u-h) + h*(2*h*u-2*r*u-h*r) := by ring

theorem away (h r u : ℤ) :
    (2*u-h)*(4*(2*r-h)^2-3*h^2) - (2*r-h)*h^2 =
      16*r^2*(2*u-h) + h*(14*h*r+2*h*u-32*r*u) := by ring

theorem left (h r u : ℤ) :
    (2*u-h-r)*(4*(-h-r)^2-3*(r-h)^2) - (-h-r)*(r-h)^2 =
      2*r^2*(u-8*h) + h*(-16*h*r+2*h*u+28*r*u) := by ring

theorem right (h r u : ℤ) :
    (2*u-r)*(4*(2*h-r)^2-3*r^2) - (2*h-r)*r^2 =
      2*r^2*(u+7*h) + h*(-16*h*r+32*h*u-32*r*u) := by ring

end JointDigits
