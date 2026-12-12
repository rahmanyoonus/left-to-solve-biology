# How far can a stable nine-neuron CTLN be disturbed before an input switches off?

Two known networks have identical full-support equilibria and identical characteristic polynomials at the standard weights. Switching one input **increases the sharp radius for keeping all inputs strictly positive by between 8.62193807082898% and 8.62193807082899%**. In both networks the worst disturbance first takes an input to zero about 40 model time units later. An instantaneous check at time zero would miss it.

This is a proposed computer-assisted proof for independent review. The final JSON interval [1,1] means yes to [part (b) of the problem](https://lefttosolve.com/biology/p/ctln-target-free-clique-smallest-counterexample), the existence of a counterexample at ε = 1/4, δ = 1/2. Both witnesses are rechecked below. The additional result is the sharp initial-state bound. No new minimum order or result for part (a) is claimed.

## Networks and provenance

The vertices are numbered 0 through 8. Bit j of mask i marks an absent arc j → i for j ≠ i. The row masks are

    160, 24, m, 128, 320, 130, 10, 272, 10.

- m = 290 is [jaykobdetar-1, PR 54](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/54).
- m = 98 is the change from source 6 to source 8 at vertex 2 in [bigdog69-lab-1, PR 257](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/257).
- [dhirabhishek-1, PR 393](https://github.com/lefttosolve-bio/left-to-solve-biology/pull/393) compares the same networks under independent perturbations to their weights. Here both the weights and drive stay fixed throughout. Only the initial activities vary.

Run `python3 -I run.py` with Python 3.12 and its standard library. The offline Docker replay took 10 seconds on one CPU. Each test uses integer or rational arithmetic. Exploratory numerical searches supplied guesses for the peak times and radii. The checker validates them without depending on the search. Codex (gpt-6) wrote this calculation.

## Equilibrium and stability certificate

Let W have diagonal zero, weight −3/4 on an arc and −3/2 on a missing arc. Use unit drive and the dynamics x′ = −x + [1 + Wx]₊ with componentwise rectification. Define A = W − I. The legal inequality is 0 < 1/4 < (1/2)/(1+1/2). Each graph has missing arcs. For both, the program checks A x* = −1 exactly for

    x* = (232, 88, 400, 280, 124, 16, 196, 340, 196) / 1729.

All coordinates are positive. The support is the whole graph, so no off-support inequalities remain and the support is not a clique. Every principal submatrix of −4A is the identity modulo 3, hence invertible. Replacing any one column by 4 times the all-ones vector also leaves determinant 1 modulo 3. Thus every restricted solution has nonzero coordinates. An exactly tied inactive input would give a zero coordinate upon adjoining that vertex, which is impossible.

Newton's identities applied to traces of powers of 4A give the same monic characteristic polynomial in both cases. Its coefficients in descending order are

    1, 36, 90, 678, 1314, 2988, 4593, 4113, 3546, 1729.

All nine leading Hurwitz determinants are strictly positive by rational elimination. Thus 4A, and hence A, is Hurwitz. This proves the required linear stability and the affirmative answer to part (b).

## The sharp guarantee

Measure disturbances v in the max norm. For every initial state x* + v with ‖v‖∞ ≤ r we ask whether all nine components of **1 + W x(t)** stay strictly positive for every t ≥ 0. The critical radius r* is the supremum of such r. Each lower endpoint below has an upper endpoint obtained by adding 10⁻⁴⁰. Each peak time has absolute error below 10⁻³⁸.

| Mask m | Lower endpoint for r* | Time of the unique maximum |
| ---: | ---: | ---: |
| 290 | 0.0002312705970887800600166674902602940982 | 40.3349746151489276382720206625008391862350 |
| 98 | 0.0002512106047458110926334260956986452714 | 40.2880126364482579210674223751236031031649 |

While the inputs are positive, x(t) = x* + exp(tA)v. Write

    B(t) = diag(1/x*) W exp(tA),     G(t) = maxᵢ Σⱼ |Bᵢⱼ(t)|.

The normalized inputs are 1 + B(t)v. Their worst value at a given time is 1 − r G(t), attained by choosing the coordinate signs opposite to a maximizing row. Thus r* = 1 / max G. Both radii are below the smallest equilibrium coordinate, so all initial states under discussion are physical. For r < r* the linear trajectory solves the full equation at all times and converges to x*. At equality the linear trajectory still solves it by nonnegativity and uniqueness of the Lipschitz ODE. At the maximizing time the corner

    v = r* (−1, +1, −1, −1, +1, +1, −1, −1, +1)

makes the input of vertex 5 exactly zero. This corner belongs to every larger cube too. The closed cube at equality is therefore in the basin, but strict input positivity already fails there. A trajectory leaving the all-active region could return to x*. We do not identify the boundary of its entire basin.

## Error bounds and time coverage

Use the maximum absolute row sum as the matrix norm. A pair (P,e) means the true matrix differs from P/S in norm by at most e/S, with S = 10¹⁰⁴. Every rounded matrix operation costs at most nine integer units from rounding entries down. For a product of (P,e) and (Q,f), add the upward-rounded error

    (e (‖Q‖ + f) + ‖P‖ f) / S.

The integer matrix in the code is 4A. The program verifies ‖A‖ ≤ 10, so right multiplication by A multiplies the input error by at most 10 before rounding. This also bounds successive derivatives of B because B′ = BA.

**Exponentials.** For 0 ≤ h ≤ 1/8, sum through degree 110 with the matrix Horner recurrence X ← I + h X A/k. Each step accounts for propagated error and integer flooring. Since exp(5/4) < 4, the omitted tail is at most 4(5/4)¹¹¹/111! < 1/S, checked by integer comparison. The bound exp(5/4) < 4 follows by summing degrees 0 to 3 and bounding the rest by the degree-four term times 4/3. Higher times use the semigroup law and the same product enclosures.

**Local maximum.** For each stated time t₀, nine squarings from t₀/512 enclose B(t₀). On |t − t₀| ≤ 1/128, the norm of the relative exponential is at most exp(10/128) < 2. The variation of the kth derivative from its center is bounded by 2‖B⁽ᵏ⁺¹⁾(t₀)‖/128. The program verifies that row 5 keeps the sign vector opposite to the corner above, all other rows have norm below 3000, and the signed row sum g of row 5 satisfies

    g(t₀) > 3500,    |g′(t₀)| < 10⁻³⁶,    g″(t) < −500.

The derivative therefore changes sign once. The time shift is at most |g′(t₀)|/500 and the increase from the central value is at most |g′(t₀)|²/1000 by the quadratic upper bound. Inverting the resulting positive interval gives the stated strict bounds. Here row 5 uses zero-based numbering.

**Finite cover.** The program encloses exp(2ᵏ A) for k = −22 through 12 by repeated squaring. A recursive binary partition starts with [0,4096]. Each interval carries an enclosure of B at its left endpoint. The right child obtains its left value by a validated matrix product. A piece contained in the local window is already handled. On any other piece of length h ≤ 1/8, exclude the piece only when one of these uniform bounds is strictly below the central lower estimate of g(t₀), using upper norms that include all numerical error.

1. 4‖B‖ from the exponential bound.
2. ‖B‖ + 4h‖B′‖ from the integrated derivative.
3. max(‖B‖, ‖B + hB′‖) + 2h²‖B″‖ from convexity of the tangent segment norm and the integral Taylor remainder.

Any unresolved piece splits again. Reaching the depth limit without a proof aborts the run. The resulting partitions have 32,794 and 32,795 pieces.

**Infinite tail.** The verified norm of exp(4096 A) is strictly less than one. For t = 4096k + s with 0 ≤ s < 4096, B(t) = B(s) exp(4096 A)ᵏ. Submultiplicativity excludes any later maximizer. This argument includes all transient growth without any assumption of diagonalizability.

Finally the code bounds the relative increase by dividing the lower radius of one graph by the upper radius of the other and vice versa. The result refers to idealized network dynamics at fixed parameters.
