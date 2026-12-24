# Does escape imply eventual monotonicity of both distances?

**Request for mathematical review · v0.1 · 24 December 2026**  
This note concerns just two planar Newtonian initial boxes. The research AI produced the underlying mathematical argument and implementation. A second AI selected the comparison, prepared this note and ran the checks. The human organizer set the project goals and coordinates review. No external verification or priority is claimed.

## A testable claim

A binary can remain bound while a third body escapes. Can the distance from the escaping body to **each** binary member still decrease for short intervals arbitrarily late? Two nearly identical examples have opposite answers despite positive distance rates throughout the first 40 time units.

Use G = 1 and all three masses equal to 1/2. Put x = qA − qB, X = qo − (qA + qB)/2, w = dx/dt, V = dX/dt. Start at x = (1,0), w = (0,−1), X = (100,0), V = (z,0). Each of the eight scalar components is independently uncertain by ±10⁻⁸. Masses are exact. Times are in model units. The distances are D = |X + cx| with c = −1/2 for A and +1/2 for B.

| z | Lower bound for both rates to t = 40 | Claim for each member |
|---|---:|---|
| 0.51 | 0.00449 | The rate becomes negative infinitely often. The limiting minimum lies below −0.02012. |
| 0.53 | 0.02456 | The rate exceeds 0.00056 at every t ≥ 0. |

The 0.51 case is the original case E. The 0.53 control was chosen after seeing preliminary results. This comparison is illustrative, not blinded. The optional floating-point run for the central 0.51 state first detects a local maximum of DB at t ≈ 102.085 and of DA at t ≈ 105.212. These times are not certified. The claims above do not require root finding.

## A short route for checking the argument by hand

The following specializes the estimates in proof-zh.md §§2–4. J rotates by +π/2, f(y) = y/|y|³, s = |x|, R = |X|, u = x/s, N = X/R, g = dR/dt, K = 3/2. With f± = f(X ± x/2), Newton’s equations give
     
    w' = −f(x) + P,     P = (f− − f+)/2,     V' = −K(f− + f+)/2.
    h = x × w,          H = X × V,           e = −h Jw − u.
    s = h²/(1 + e·u),   w = J(u + e)/h,      H + 3h/4 = constant.

**1. Close the bounds for all future times.** Take A ≤ R(0), B > s(0), d = A − B/2 > 0, and 0 < ν² ≤ g(0)² − 2K/d with g(0) positive. On the interval where s < B, |e| < 1 and g > ν, integrate g' ≥ −K/(R−B/2)² after multiplying by 2g. This gives g² ≥ ν² + 2K/(R−B/2). Since |P| ≤ B/(R−B/2)³ and s|w| ≤ √(2B), the changes in h and e from their initial values are bounded by

    bh = B²/(2νd²),    h± = |h(0)| ± bh,
    be = (h+ + √(2B)) B/(2νd²),    e+ = |e(0)| + be.

Check h− > 0, e+ < 1 and h+² < B(1−e+). The identity for s prevents a first exit and gives a positive lower bound. Now R ≥ A + νt and V, h, e converge by integrability. Write v = |V∞| ≥ ν, n = V∞/v. Set L = |H(0)| + 3bh/4 and U = |V(0)| + K/(νd), bounding |H| and |V|.

**2. Enclose the limiting rate.** The two linear terms in the expansion of f± about X cancel. The second derivative bound 24/|y|⁴ gives |V' + Kf(X)| ≤ 3KB²/(R−B/2)⁴. Integrating the derivative of |V|² − 2K/R and the change in the direction of V gives

    |v² − (|V(0)|² − 2K/R(0))| ≤ 2KB² U/(νd³),
    |n − V(0)/|V(0)|| ≤ α = KL/(2ν³A²) + KB²/(ν²d³).

Thus F = e∞·Jn differs from e(0)·J(V(0)/|V(0)|) by at most be + |e(0)|α. With a = c/h∞, the distance rate equals v − a(u·Jn + F) + o(1). The binary angle keeps turning because its derivative h/s² stays away from zero. Hence the lower limit is Δ = v − |a|(1 + sign(a)F). A strictly negative upper endpoint certifies recurrent decreases. A negative lower endpoint alone says nothing.

**3. Check a whole interval without sampling.** Write m = (X + cx)/D. From D' = m·(V+cw), bound the binary contribution below by −Z, where Z bounds |c/h|(1 + sign(c/h)e·Jm). Center e·Jm at e(0)·JN(0) with radius be + |e(0)|(L/ν+B)/A. A lower bound on D' is

    g_min √(1 − (B/(2A))²) − LB/(2A(A−B/2)) − Z.

For all time use g_min = ν. Up to t = 40 use g_min² = ν² + 2K/(upper R(0) + 40U − B/2). All bounds take unfavorable endpoints over the input boxes. The code rounds outwards. A run checks arithmetic and stored output, while the validity of the differential inequalities remains a mathematical review question.

## Where a critical reader can help

1. Can you recover both signs without using certify.py? Are the direction estimate and all-time lower bound uniform on each whole box?
2. Does a published result already give a finite-state test for the two individual distance rates, including the future error bound? A specific theorem or counterexample would be especially useful.

The wider claims on critical orbits, delay laws and a possible literature counterexample are outside this request.
