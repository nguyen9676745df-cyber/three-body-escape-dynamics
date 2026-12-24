# How late can the first decrease occur? A planar three-body example

[中文推导](delay-zh.md) · [Input and output](challenge.json) · [Base inequalities](review-en.md) · [Repository overview](README.md)

**Review note, v0.2.** This constructed example separates escape from monotone growth of the two individual distances. For both members the first decrease occurs after more than 856 million binary revolutions. The waiting times differ by a factor exceeding 1022. Both distances tend to infinity and each has infinitely many intervals of decrease. The example alone does not establish arbitrarily long delay or its prevalence.

### Input and observable

Use the planar Newtonian equations with gravitational constant 1 and all three masses 1/2. Write $x=q_A-q_B$, $X=q_o-(q_A+q_B)/2$, $w=\dot x$, $V=\dot X$. The input box is centered at

$$
x=(1,0),\quad w=(0.000000000999,-1),\quad X=(10^8,0),\quad V=(0.50000002949949913003,0)
$$

with independent uncertainties of $\pm 10^{-16}$ in each of the eight scalar components. Masses are exact. Let $R=|X|$, $g=\dot R$, $D_i=|X+c_i x|$, $c_A=-1/2$, $c_B=+1/2$. Time is in model units. Count revolutions of $x$ in an inertial frame. Measure the first decrease by $\tau_i=\inf\{t\ge0:\dot D_i(t)<0\}$. The boundary itself has zero derivative.

### How the finite-distance correction delays the first decrease

Use the [equal-mass estimates](review-en.md) with $N=X/R$, $u=x/|x|$, $m=(X+cx)/D$, $h_t=x\times w$, $H_t=X\times V$, $e_t=-h_tJw-u$, and $J$ a positive quarter-turn. Write $h,e,n,v$ for the limits of $h_t,e_t,N,g$. Here $h_t<0$. For either member put

$$
\sigma=\operatorname{sgn}(c/h),\qquad T_i=\frac{1+\sigma e\cdot Jn}{2|h|},\qquad d_i=T_i-v.
$$

The limiting minimum of the distance rate is $-d_i$, stored as gap. The chosen state gives $d_A$ near $10^{-9}$ and $d_B$ near $10^{-12}$, both strictly positive. The extra outward speed at finite radius is approximately $3/R$. It initially masks both small advantages.

The base test encloses the entire future. Use the following relaxed constants, where A and B without subscripts are scalar bounds:

$$
A=99999999,\quad |x|< B=1.03,\quad \nu=0.499<g,v<U=0.501,\quad |V|<U,\quad |H_t|< L=0.001,
$$

$$
h_-=0.99<|h_t|<h_+=1.01,\qquad |e_t|<\bar e=10^{-7}.
$$

Set $r_*=1-B/(2A)$. Reapply the outer energy bound from the current radius and use $|V|^2=g^2+H_t^2/R^2$. Then

$$
v^2+3/R-L^2/R^2-C/R^3\le g^2\le v^2+3/R+C/R^3,
\qquad C=\frac{3B^2U}{\nu r_*^3}.
$$

Likewise $|h_t-h|\le b_h/R^2$, $|e_t-e|\le b_e/R^2$, with

$$
b_h=\frac{B^2}{2\nu r_*^2},\quad b_e=\frac{(h_++\sqrt{2B})B}{2\nu r_*^2}.
$$

The actual line of sight rotates. Since $|m-N|\le B/R$ and $|\dot N|\le L/R^2$, we have $|m-n|\le(B+L/\nu)/R$. We also have $1-m\cdot N\le B^2/(4R^2)$ by the tangent cone of a disk of radius $B/2$ centered at $X$, and $|m\cdot JN|\le B/(2Rr_*)$. In $\dot D=m\cdot(V+cw)$ use $w=J(u+e_t)/h_t$. The worst negative inner projection occurs at $u=\sigma Jm$. Its magnitude there is $(1+\sigma e_t\cdot Jm)/(2|h_t|)$. Thus for all phases, $\dot D_i\ge g-T_i-b_1/R-b_2/R^2$. At the specified orientation, $\dot D_i\le g-T_i+b_1/R+b_2/R^2$, where

$$
b_1=\frac{\bar e(L/\nu+B)}{2h_-},\quad
b_2=\frac{b_e}{2h_-}+\frac{b_h}{h_-^2}+\frac{UB^2}{4}+\frac{LB}{2r_*}.
$$

The relative angular speed has constant sign and magnitude at least $h_-/B^2-(U+1/h_-)/(Ar_*)>2\pi/7$. Indeed $|w|\le(1+\bar e)/h_-$, so this subtracts an upper bound on the angular speed of $m$. Every interval of length seven therefore contains the specified orientation. Dividing $R(g^2-v^2)$ by $g+v$ and including the preceding errors gives

$$
\dot D_i\ge-d_i+2.99/R\quad\text{at every phase},\qquad
\dot D_i\le-d_i+3.01/R\quad\text{at the specified orientation}.
$$

### Timing and reproducibility

For $0<d_-\le d_i\le d_+$, the radial bounds $A+\nu t\le R(t)\le 100000001+Ut$ give

$$
\frac{2.99/d_+-100000001}{U}\le\tau_i\le\frac{3.01/d_--A}{\nu}+7.
$$

For the upper bound, first exceed the critical radius strictly, wait at most seven time units and take a limit from above. Multiply the lower time bound by $7h_-/(44B^2)$ for a conservative turn count since $2\pi<44/7$.

| Member | Outward rounded time bracket | Minimum completed turns |
|---|---:|---:|
| A | $[5.7684,5.8317]\times10^9$ | 856,379,005 |
| B | $[5.9650,6.0348]\times10^{12}$ | 885,560,881,211 |

The unrounded lower bound for B divided by the upper bound for A exceeds 1022.86. The two endpoints in turns_lower and ratio_lower enclose the computed **lower bound**, not the unknown actual quantity.

Run [challenge.py](challenge.py) with Python 3 and the standard library to reproduce the interval output. The [design note](加试预测.md) documents the chosen targets. Its checksum identifies the file, not the date of the prediction. [audit_delay.py](audit_delay.py) reads only the input fields and works with separate rational estimates. It uses wider gap errors and tighter constants 2.993 and 3.007. The two checks share analytical assumptions. Neither is an external review or a formal proof. The human organizer set the research goals. AI systems performed the derivation, implementation, arithmetic checks and preparation of these notes.

The most useful challenges would be an error in the moving line-of-sight estimates, a gap in the seven-unit recurrence argument, or a reference giving comparable finite-state bounds on the first decrease.
