# The path sum over all causal sets with the smeared action

**Arhan Canli** (Quantavane). Preprint, version 1.2, 24 December 2026: [`paper/main.pdf`](paper/main.pdf). Not peer reviewed. Not proved in Lean.

In causal set theory spacetime is a finite partial order, a causal set, and quantum gravity is a sum over all of them, weighted by exp(iS/ħ). Almost all large partial orders have three layers and look nothing like a spacetime. The question is whether the phases remove them.
The action that is often used in simulations is the Benincasa-Dowker-Glaser action *smeared* over an intermediate length ℓ_k ≥ ℓ, where ℓ is the discreteness length. The smearing makes the fluctuations of the action small. This paper is about the sum over **all** causal sets with n elements with the smeared action.

In four dimensions put ε = (ℓ/ℓ_k)⁴. The *phase per link* is β = (4/√6)(ℓ/ℓ_p)² ε^(3/2), with ℓ_p² = 8πGħ.

**Scope first.**
- The sum is compared with the *number* of causal sets. That the ratio is small does not show that causal sets like spacetimes dominate the sum.
- The theorems hold for n ≥ n₀. The number n₀ is not explicit and must be very large. Nothing about the theorems can be seen at sizes that can be enumerated.
- Every causal set has the weight 1 and the pure phase exp(iS/ħ). Real weights, other measures and restricted classes such as two-dimensional orders are not treated.

## Results
**Theorem 1 (fixed smearing).** Fix ε in (0,1] and ℓ/ℓ_p.
(a) If β is not a multiple of 2π, there is c > 0 such that for all large n the modulus of the sum is at most 2^(-cn²) times the number of causal sets. This holds for labelled orders, for naturally labelled orders and for isomorphism classes.
(b) If β is a multiple of 2π, there is no suppression: the ratio of the modulus to the number of causal sets tends to 1. This is proved for labelled orders and for isomorphism classes.

So for these two ensembles the exceptional couplings are known exactly. There are none for ℓ < 1.96 ℓ_p.

**Theorem 2 (smearing that grows with n).** Fix ℓ/ℓ_p, put k₀ = (4/√6)(ℓ/ℓ_p)², and let ε → 0 with n. Then L = n^(1/4) ℓ is the size of the causal set. For labelled orders and isomorphism classes:

| Smearing | In lengths | Ratio of the sum to the number of causal sets, large n |
|---|---|---|
| ε ≥ n^(-1/7) log₂ n | ℓ_k ≤ ℓ (L/ℓ)^(1/7) (log₂ n)^(-1/4) | at most 3 exp(-k₀² ε³ n²/12800) (also for naturally labelled orders) |
| ε n^(1/3) bounded below | ℓ_k ≤ C (ℓ²L)^(1/3) | at most exp(-εn/21) |
| 84 (ln n)/n ≤ ε ≪ n^(-1/3) | (ℓ²L)^(1/3) ≪ ℓ_k ≤ L (84 ln n)^(-1/4) | (1+o(1)) \|cos(β/2)\|^(n²/4) = exp(-o(n)); the sum is asymptotically, up to a common phase, the sum over three-layer orders |
| 60 (ln n)/n ≤ ε ≪ n^(-2/3) | ℓ^(1/3) L^(2/3) ≪ ℓ_k ≤ L (60 ln n)^(-1/4) | tends to 1 |

The three-layer sum is T_n(z) = Σ_m C(n,m) 2^(n-m) (1+z)^(m(n-m)) with z = exp(-iβ).

**General theorem.** The bound of Theorem 1(a) holds for every action S = Σ φ(number of elements between x and y), summed over the pairs x < y, if φ(m) approaches a constant exponentially fast, or is equal to a constant plus C·m^(-s) for all large m with some s > 0, and b φ(0) is not a multiple of 2π. This includes the smeared actions in all dimensions. The paper has a form with explicit dependence on the tail.

**Averaging scales.** The length (ℓ²L)^(1/3) occurs in the literature: Benincasa and Dowker quote it as a rough estimate for how large ℓ_k must be in four dimensions. Their sentence is about the action without smearing; using this length as a scale for the smeared action is our reading. The estimate goes back to one of Sorkin for the fluctuations of the discrete d'Alembertian at single elements. This is a heuristic and not a theorem, and Sorkin notes that sums over elements or over causal sets may make an intermediate length unnecessary. For the averaging scales suggested by this estimate the phases of the smeared action reduce the sum only by a factor exp(-o(n)).

**Not proved.**
- That three-layer orders dominate the whole sum at a small *fixed* phase per link. For the action without smearing this is known (second paper below). For the smeared action it is stated in the paper as an open question.
- For naturally labelled orders: the value at the exceptional couplings and the comparison with three layers.
- For ε between n^(-1/3) and n^(-1/7) log₂ n: anything better than exp(-εn/21).
- For ε ≤ 10 (ln n)/n at fixed ℓ/ℓ_p, that is for ℓ_k close to the size of the whole causal set: anything. (The theorem is stated from 60 (ln n)/n on.)

## The idea
In a typical order most links between the middle and the upper layer can be switched on or off freely. Without smearing this changes only the number of links in the action, so each switch gives a factor smaller than 2 in place of 2. With smearing a switch also changes the weights of many longer intervals a little. A small error for each order is not good enough, because the errors add up in absolute value.
What helps is that the weight of an interval with m elements is a superposition of powers w^m with |w| < 1. If m is a constant plus a sum of bits, w^m is a *product* over the bits. So the disturbance can be expanded, every term is again a product over the bits, and it costs only a factor that is small against the gain.

## What is used
- [The path sum over all causal sets is smaller than the number of causal sets by a factor 2^(-cn²)](https://github.com/arhancanli/quantavane-causal-set-sum), version 2.0: the switching lemma and the count of free links. Its main theorem is proved in Lean 4.
- [Three-layer orders dominate the causal set path sum near zero coupling](https://github.com/arhancanli/quantavane-causal-set-near-zero-coupling), version 2.4: the number of orders, and of isomorphism classes, up to an exponentially small relative error. These two statements are proved in Lean 4 there, the second one with a smaller exponent, which is enough here.
- The container theorem of Saxton and Thomason (arXiv:1204.6595), only for smearing that grows with n.

What is new in this paper is proved by hand and is **not** in Lean.

**Earlier work.** Dhar (1978) and Kleitman and Rothschild (1975) on the number of partial orders. Loomis and Carlip (1709.00064), Mathur, Singh and Surya (2009.07623), Carlip, Carlip and Surya (2209.00327, 2311.18238) on the suppression of layered orders with the action without smearing; the last paper contains a remark that nonlocal actions reduce to the link action for typical layered orders. The smeared action is due to Sorkin (gr-qc/0703099), Benincasa and Dowker (1001.2725) and Dowker and Glaser (1305.2588); Dowker, Liu and Lloyd-Jones (2501.00139) study its mean over sprinklings.
Four preprints on Zenodo, all older than the first version of this paper, study exact sums over classes of layered orders; none treats the sum over all orders. S. Kaneko ([7 October 2026](https://doi.org/10.5281/zenodo.23128024)) finds a class of three-layer orders whose sum with the link action grows like exp(0.049 n²) at a coupling where the leading-order estimates predict suppression. An anonymous preprint ([2 December 2026](https://doi.org/10.5281/zenodo.24751936)) shows for two-layer orders that the exact sums do not follow the leading-order estimate; with each isomorphism class counted once, the sum is exponentially large in n² at phase π per link, and for infinitely many n on a set of couplings of positive measure in the window where suppression was predicted. D. Rozhkov ([6 December 2026](https://doi.org/10.5281/zenodo.24890587)) and D. V. Vi ([14 December 2026](https://doi.org/10.5281/zenodo.25191827)) study three-layer orders with the full action in d = 4. Vi also treats the smeared action: certain blocks of the sum over three-layer orders have no bound that is uniform in their size. We found these works on 23 December 2026, after version 1.0 was public.
There is also earlier numerical work on the smeared action. N. Adamini ([16 December 2026](https://doi.org/10.5281/zenodo.25306550), [programs and results](https://github.com/nicolasadamini/causal-set-gravity-lambda)) samples orders with 10 to 22 elements by Monte Carlo, with the smeared action in d = 4 and ε = 1/4, and three-layer orders with up to 64 elements. The mean of the phase factor, divided by the same mean over sprinklings into Minkowski space, falls from 0.66 to 0.080 between n = 10 and n = 22 at (ℓ/ℓ_p)² = 1.2. These are numbers at finite n and not a theorem. We overlooked this work in versions 1.0 and 1.1.

On the sum over all orders with the smeared action there is one earlier theorem that we know of, in [Lower bounds for the path sum over causal sets](https://github.com/arhancanli/quantavane-causal-set-lower-bound) by the same author: for ε ≤ 1/8 the sum is exponentially large in n² for most small phases per link, but no single coupling is decided there. It does not contradict Theorem 1(a), because the constant c there is very small. If you know another one, please open an issue and it will be credited.

**Version 1.2** (24 December 2026) adds the credit to Adamini, and says "no earlier theorem" where version 1.1 said "no earlier result". **Version 1.1** (23 December 2026) adds the credit to the four preprints. The theorems, the proofs and the programs are unchanged.

## What a reader should check
The two steps to read with most care are Lemma 10 (what a switch does to the other intervals) and Proposition 13 (the expansion over matchings). For smearing that grows with n also Section 7, which goes through the first paper and lists every place where n must be large.

## Programs
Four small programs in Python, without further packages, a few seconds in total. Details are in `programs/README.txt`.

| Program | What it does |
|---|---|
| `check_action.py` | the definition of the smeared action, in exact fractions; with a wrong definition it must fail |
| `check_switching.py` | Lemma 10 on small orders, with controls |
| `check_sums.py` | the path sums over all orders with at most 6 elements, three ensembles, two methods |
| `check_three_layers.py` | the bounds in the proof of Proposition 13 and the constant in Lemma 12 |

The proofs do not depend on the programs, and the sums for n ≤ 6 neither support nor contradict the theorems.

## Use of AI
Artificial intelligence was used for assistance in this work: in finding and writing the proofs, the programs, the search of the literature, the internal checks and the text. The author takes responsibility for the content.
Nobody outside the project has checked it yet.

## Licence
Copyright (c) 2026 Arhan Canli (Quantavane). Text: CC BY 4.0 (`LICENSE`). Programs: MIT (`LICENSE-CODE`).
