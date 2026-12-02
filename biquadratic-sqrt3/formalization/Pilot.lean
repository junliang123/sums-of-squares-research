import Std

/-
Small kernel-checkable starting lemmas using only Lean's standard library.
This file does not prove the five-square obstruction, the real-analytic bounds,
the maximal-order identification, or the number-field theorem.
Pairs represent integer coefficients; no ring-of-integers identification is assumed.
-/

namespace Biquadratic.Pilot

abbrev ZPair := Int × Int

def add (x y : ZPair) : ZPair := (x.1 + y.1, x.2 + y.2)

def mul (x y : ZPair) : ZPair :=
  (x.1 * y.1 + 3 * x.2 * y.2, x.1 * y.2 + x.2 * y.1)

def sumPairs (xs : List ZPair) : ZPair := xs.foldr add (0, 0)

def aCoefficients : List ZPair :=
  [(1, 0), (0, 0), (0, 0), (1, 0), (1, 1), (1, 0)]

def bCoefficients : List ZPair :=
  [(0, 0), (1, 0), (1, 0), (1, 0), (1, 1), (0, -1)]

theorem six_square_a_coefficients :
    sumPairs (aCoefficients.map (fun x => mul x x)) = (7, 2) := by
  decide

theorem six_square_b_coefficients :
    sumPairs (bCoefficients.map (fun x => mul x x)) = (10, 2) := by
  decide

theorem six_square_cross_coefficients :
    sumPairs (List.zipWith mul aCoefficients bCoefficients) = (5, 1) := by
  decide

-- This integer-coordinate statement is not yet the ring-valued Gram recovery theorem.
theorem integer_gram_recovery (U V W A B C T k : Int)
    (hV : V = C)
    (hU : U + k * V = A + k * C)
    (hW : 2 * W + T * V = 2 * B + T * C) : U = A ∧ W = B := by
  subst V
  constructor <;> omega

-- Integer-valued squeezing; the implication "zero field norm implies zero element"
-- remains a separate obligation in the full formalization.
theorem integer_norm_gap (p q : Int)
    (lower : -1 < p * p - 3 * q * q)
    (upper : p * p - 3 * q * q < 1) : p * p - 3 * q * q = 0 := by
  omega

-- Denominator-cleared endpoint arithmetic only, not the monotonic analytic bound.
theorem odd_endpoint_fraction :
    (13400 : Nat) * 6372 * 125000 = 106731 * 100000000 := by decide

theorem odd_endpoint_strict : (106731 : Nat) < 125000 := by decide

theorem even_endpoint_fraction :
    (6600 : Nat) * 9687 * 500000 = 319671 * 100000000 := by decide

theorem even_endpoint_strict : (319671 : Nat) < 500000 := by decide

#print axioms six_square_a_coefficients
#print axioms six_square_b_coefficients
#print axioms six_square_cross_coefficients
#print axioms integer_gram_recovery
#print axioms integer_norm_gap
#print axioms odd_endpoint_fraction
#print axioms odd_endpoint_strict
#print axioms even_endpoint_fraction
#print axioms even_endpoint_strict

end Biquadratic.Pilot
