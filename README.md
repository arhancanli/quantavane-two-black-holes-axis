# The total area of two static black holes on an axis in a universe with a positive cosmological constant

**Arhan Canli** (Quantavane). Preprint, version 2.0, 25 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed.

## The question
A static region with cosmological constant Λ > 0 lies between black hole horizons of total area A_b and a cosmological horizon of area A_c (units G = c = 1). Is

(T) A_b + A_c + √(A_b A_c) ≤ 12π/Λ ?

For one black hole and matter with the dominant energy condition the answer is yes. For several black holes the weaker bound A_b + A_c < 12π/Λ is known if one horizon is larger than 4π/Λ. Here A_b is the sum of the areas of all black holes. The main results are about two black holes, with A_b = A_1 + A_2.

## The result
The region is a ball without two balls, the horizons are nondegenerate, the metric is smooth across them, there is an axis of symmetry, and the matter obeys the dominant energy condition.

**Theorem 1.** A_c ≤ φ(A_1) + φ(A_2), where φ(a) is the solution x of a + x + √(ax) = 6π/Λ, and φ(a) = 0 for a > 6π/Λ.

**Corollary 2.** If A_1 = A_2, then (T) holds.

**Corollary 3.** (T) holds up to the factor 1.1028, and the total area is less than 12π/Λ. (At most one of the three horizons is larger than 4π/Λ. The paper calls it the cosmological one; with other names the left side of (T) is not larger. The bound for the total area alone is known without an axis and under weaker conditions.)

For unequal areas the paper also has a sufficient condition for (T). It compares the affine lengths of two light rays. Without such a condition the case of unequal areas is open, except for small black holes (see "Examples").

If one horizon is larger than 4π/Λ, a numerical maximum gives the factor 1.088 in the place of 1.1028. It uses Theorem 1, the known inequality for each pair of horizons and two known inequalities for the total area. This is a number from a program, not a theorem.

**Theorem 10 (any number of black holes on the axis).** Let the region be a ball without N ≥ 2 balls, with the other hypotheses as above. Then A_c ≤ φ(A_i) + φ(A_j) for each pair of the black holes. So 2a + A_c + √(2a·A_c) ≤ 12π/Λ if two of them have the same area a.

For three and more black holes this does not contain (T). The paper also has a sufficient condition for (T) in this case: each black hole gets a belt of the cosmological horizon in proportion to its area, and one number for each circle between two belts must not decrease from one black hole to the next (Proposition 13).

## Why it is true
Cut the region along the light rays from the two black holes to one circle of the cosmological horizon. The Gauss-Bonnet theorem gives a bound for the part of each black hole, 6π/Λ times 1 + b₁ and 1 − b₂, where b₁, b₂ are integrals along the two rays. The quotient of b and the affine length of the ray does not decrease from one black hole to the other. So there is a circle for which both bounds are 6π/Λ or less, or one of the two bounds is 6π/Λ or less with the whole cosmological horizon, which is even more.

For (T) with unequal areas b itself would have to be monotone, not only its sign. In vacuum the paper has an exact formula for the change of b along the axis (Proposition 9). One term in it has no sign. At a fixed distance from a small black hole in de Sitter space the change is only of second order in its mass; close to the black hole this does not hold.

## What it says in simple cases
- Two tiny black holes in de Sitter space, with areas 16πm₁² and 16πm₂²: A_c lies below the area of the empty space by at least the fraction 2√(Λ/3)·(m₁ + m₂)/√2, to leading order. (T) would have √(m₁² + m₂²) in the place of (m₁ + m₂)/√2. The two agree for equal masses. The distance of the black holes does not enter.
- N small black holes of equal mass m on an axis: Theorem 10 gives √2·m in the place of (m₁ + m₂)/√2, and (T) would have √N·m.
- One black hole (A_2 → 0): Theorem 1 is then weaker than the known inequality for one black hole. It does not replace it.
- A_1 = A_c = 4π/Λ, as for the Nariai solution: (T) leaves no room for a second black hole; what is proved leaves room for one of 0.21 times this area. This is where the factor 1.1028 comes from. We know no such state.

## Examples
Smooth states with matter and any number of small black holes, also of equal area, are constructed in the paper. In vacuum there are the states of LeFloch and Rozoy with two small black holes, which can be chosen with exactly equal areas, so that the sharp inequality (T) applies to them, those of McCormick with any number of small black holes on an axis, and the numerical binaries of Dias, Gibbons, Santos and Way, with two equal black holes. For the states of LeFloch and Rozoy in de Sitter space, and for those of McCormick, (T) holds also for unequal masses if the ratios of the masses are fixed and the black holes that are put in are small enough. How small is not said; see [the companion paper](https://github.com/arhancanli/quantavane-several-small-black-holes).

## Any number of black holes, without an axis
The paper collects partial answers that follow from two earlier preprints: if one horizon is larger than 4π/Λ, then (T) holds up to the factor 1.381, for exactly two black holes with the dominant energy condition up to 1.29, and (T) itself holds if the Komar mass of the black holes and the matter is large enough. For three horizons that are all at most 4π/Λ the factor is 1 + √2/3.

## What was known
- K. Maeda, T. Koike, M. Narita, A. Ishibashi ([arXiv:gr-qc/9712029](https://arxiv.org/abs/gr-qc/9712029)): the inequality for one black hole, 1997, without equilibrium, with a hypothesis on foliations of null hypersurfaces.
- G. W. Gibbons ([arXiv:hep-th/9809167](https://arxiv.org/abs/hep-th/9809167)): the same for time symmetric slices with an inverse mean curvature flow, 1998.
- [One black hole in equilibrium, without such hypotheses](https://github.com/arhancanli/quantavane-horizon-area-law-matter), [each pair of horizons](https://github.com/arhancanli/quantavane-horizon-area-law-dynamical), [the bound 12π/Λ for the total area](https://github.com/arhancanli/quantavane-horizon-area-bound), and [several small black holes](https://github.com/arhancanli/quantavane-several-small-black-holes), with more on earlier work.
- O. J. C. Dias, G. W. Gibbons, J. E. Santos, B. Way ([arXiv:2303.07361](https://arxiv.org/abs/2303.07361)): numerical binaries with two equal black holes; their numbers satisfy (T).
- P. G. LeFloch, L. Rozoy ([arXiv:2610.34555](https://arxiv.org/abs/2610.34555), [arXiv:2611.31019](https://arxiv.org/abs/2611.31019)): static vacuum states with a circle action and two small black holes, in de Sitter space and in addition to a Schwarzschild-de Sitter black hole; S. McCormick ([arXiv:2612.13691](https://arxiv.org/abs/2612.13691)): with any number of small black holes on an axis.
- The level set method: D. Stern ([arXiv:1908.09754](https://arxiv.org/abs/1908.09754)); S. Hirsch, D. Kazaras, M. Khuri ([arXiv:2002.01534](https://arxiv.org/abs/2002.01534)).
- Integral formulas for static metrics with the null energy condition: J. Li, C. Xia ([arXiv:1603.02201](https://arxiv.org/abs/1603.02201)); S. Borghini, M. Fogagnolo ([arXiv:2307.14618](https://arxiv.org/abs/2307.14618)).

## What is not shown
- (T) for two black holes of unequal area in general.
- (T) for three and more black holes on an axis, also of equal area, apart from Theorem 10, the condition of Proposition 13 and small black holes.
- (T) without an axis, apart from the partial answers above.
- Rotating black holes, degenerate horizons, other regions, strings on the axis, weaker conditions on the matter.

## Programs
Python 3.9 or newer; numpy (version 2) and scipy. Each program ends with one RESULT line and contains controls: wrong formulas that it has to reject. No proof depends on a program.

| Program | What it tests |
|---|---|
| `constants.py` | rational arithmetic and floating point: the constants 1.1028, 1.381, 1.29 and the steps that lead to them |
| `sds_rays.py` | floating point: the integrals along light rays in de Sitter and Schwarzschild-de Sitter space, and the bound for the part of one black hole |
| `along_axis.py` | floating point: the formula for the change of b along the axis against differences of neighbouring rays in Schwarzschild-de Sitter space, its size for small masses, and the number 1.088 |
| `lens_identity.py` | floating point: the integral identity between two light rays, for freely chosen functions |

    cd programs && ./run_and_check.sh python3 constants.py

The paper compiles with any LaTeX: `pdflatex main.tex` twice.

## Status
Not peer reviewed, and nobody outside the project has checked it. The proofs have not been formalized in a proof assistant. AI tools were used for assistance in all parts of this work: finding and writing the proofs, the programs, the literature search, the internal checks and the text. The author takes responsibility for the content.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
