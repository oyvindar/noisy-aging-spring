# A Gumbel limit for the kick cutoff

How much does the cutoff vary around its typical scale? The [near-critical paper](../critical-limit/near-critical-kicks.pdf) states the limit on page 1, proves it on pages 11–12 and compares it with the numerical curve on page 13. This page gives the calculations and a second-order expansion. The AI-assisted proof awaits independent review.

A kick at age a starts from equilibrium with positive velocity. On each realization of the friction, T is the earliest age from which a kick never turns. Fix ε, σ > 0, zero mean friction and H = 1/2. Write

```math
p=\tfrac12+\delta,\quad c=\varepsilon/\sigma,\quad L=\log(1/\delta),
\quad V_\delta=c\max(1,T)^\delta,\quad W_\delta=V_\delta^2/2 .
```

All logarithms are natural. As δ decreases to zero, the limit is

```math
\Pr\left(W_\delta-L+\tfrac12\log(4\pi L)\le x\right)
\longrightarrow G(x)=\exp(-e^{-x}).
```

**Why the logarithmic correction matters.** In log time, the spring gets many chances to encounter a large rise in the integrated friction. The integrated exit rate is approximately the normal upper tail divided by δ. The factor 1/u in the normal tail shifts the center by half a logarithm. Even after this correction the convergence can be slow. Keeping the full integral gives a much closer approximation at small δ.

## Does the formula explain the curve?

For a kick at age a, set $`u=ca^\delta`$. Evaluating G at $`-\log I_1(u)`$ gives the approximation $`F(a)\approx\exp[-I_1(u)]`$. There are no fitted parameters. The solid line comes from solving the moving-boundary equation. The dashed line integrates the reciprocal mean exit time.

![Numerical and predicted probabilities on the left and their signed differences in percentage points on the right.](comparison.png)

| δ | Range of log₁₀ a | Largest absolute gap (pp) | Refined near the peak (pp) |
|---:|---:|---:|---:|
| 0.010 | 15–60 | 2.678 | 2.676 |
| 0.003 | 80–230 | 1.204 | 1.200 |
| 0.001 | 300–750 | 0.552 | 0.544 |

Each row uses 91 equally spaced log ages at ε = σ = 1. The first row reuses the [animation samples](../critical-limit/curve.csv). The [full table](curves.csv) also includes nine points around each peak with twice the spatial and temporal resolution and half the log-age step. The right panel uses the numerical no-turn probability as its horizontal axis to align the curves. Positive gaps mean the formula underestimates that probability.

These are sampled numerical comparisons. They cannot establish an asymptotic rate or certify the continuous error. At δ = 0.01 the formula predicts a median near $`10^{38.37}`$ compared with $`10^{37.95}`$ from the solver. The [independent median bracket](../critical-limit/README.md) is wider.

## A quantitative form

Use the standard normal density φ and upper tail Ψ. For j = 1, 2 define

```math
M_j(z)=\sqrt{2\pi}\int_0^z e^{t^2/2}(1-2\Psi(t))^j\,dt,\qquad
J_j(u)=\int_u^\infty\frac{dz}{z M_j(z)},\qquad I_j(u)=J_j(u)/\delta.
```

The reciprocal of the mean exit time from the center of a fixed Ornstein–Uhlenbeck interval is 1/M₁. Integrating this lower bound on the principal exit rate over the widening interval gives I₁. Define the increasing transform

```math
Z_\delta=-\log I_1(V_\delta).
```

For every fixed K > 0, pages 11–12 give

```math
\sup_{|x|\le K}\left|\Pr(Z_\delta\le x)-G(x)\right|
=O_K(\delta L\log L)=o(\sqrt{\delta L}).
```

The implicit constant can depend on the fixed strengths. This is a compact-range estimate. It gives no uniform control in the far tails.

## Derivation from the spring inequalities

### 1. Locate the test age

For bounded x let u solve $`J_1(u)=\delta e^{-x}`$. The integral is continuous, strictly decreasing and tends to zero at infinity, so there is a unique large solution for small δ. It eventually exceeds c. Then

```math
\Pr(Z_\delta\le x)=F(a),\qquad F(a)=\Pr(T\le a),\qquad
a=(u/c)^{1/\delta}.
```

By differentiating numerator and denominator in the ratio, $`M_j(z)\sim1/(z\phi(z))`$ at infinity. Integrating the resulting asymptotic equivalence gives $`J_j(u)\sim\Psi(u)\sim\phi(u)/u`$. Consequently, uniformly on compact x intervals,

```math
\frac{u^2}{2}=L-\tfrac12\log(4\pi L)+x+o(1),
\qquad u\phi(u)=O_K(\delta L).
```

In particular, log a grows like log L divided by 2δ. Both of the comparison errors η and E below decay faster than any fixed power of δ.

### 2. The first bounds from fixed intervals

Pages 6–7 of the [near-critical note](../critical-limit/near-critical-kicks.pdf) compare the spring with survival of the absolute value of a stationary Ornstein–Uhlenbeck process. Its covariance is $`e^{-|s-t|/2}`$. The exact comparison wall for the central Brownian problem is $`u e^{\delta s}(1+e^{-s})^p`$ on the full line. Define

```math
\eta=\frac{16\sqrt{\log a}+3\log(a)/\sigma}{ca^p},
\quad E=4(a^{-4}+a^{-3}/3),
\quad r_0=\log(1/(2\delta)).
```

```math
v=u(1-\eta),\qquad w=u(1+\eta)e^{\delta r_0}(1+2\delta)^p,
\qquad \ell=1/M_2(v).
```

For sufficiently small δ we have 2ℓ < 1. The inequalities give

```math
\exp\left[-\left(\sqrt{I_2(v)}+
\sqrt{\frac{2\ell}{1-2\ell}}\right)^2\right]-4\Psi(v)
\le F(a)\le \exp[-I_1(w)]+E .
```

Both tails of the diffusion are already included in the exit problem on (−z,z). Adding another factor of two to the rate would shift the limit incorrectly.

### 3. What the block estimate gives

Mills' inequality bounds the integrand of $`M_1-M_2`$ by a constant times 1/t above t = 1. Thus the difference is $`O(\log z)`$. Dividing by $`M_2(z)`$ yields a relative error of order $`z\phi(z)\log z`$, which decreases for all sufficiently large z. Integrate from v upwards to obtain

```math
1\le\frac{I_2(v)}{I_1(v)}
\le 1+O_K(\delta L\log L),
\qquad \ell=O_K(\delta L),\qquad \Psi(v)=O_K(\delta).
```

The shifts of the starting level have a smaller effect than the square root term. Indeed,

```math
\frac{d\log J_1(z)}{d\log z}
=-\frac{1}{M_1(z)J_1(z)}\sim-z^2 .
```

On the interval from v to w the magnitude is $`O_K(L)`$, and $`\log(w/v)=O(\delta L)`$. Hence both $`I_1(v)`$ and $`I_1(w)`$ differ from $`e^{-x}`$ by $`O_K(\delta L^2)`$. In the lower bound the square root penalty contributes $`O_K(\sqrt{\delta L})`$, which dominates all the other errors. This gives a first compact-range bound of order $`\sqrt{\delta L}`$.

The first limit follows by monotonicity and the expansion of the test level in step 1. For fixed x, use the two rate quantiles at x − h and x + h to bracket the centered event, then let h decrease to zero.

### 4. How to improve the rate

Instead of restarting with a stationary survival estimate on each block, let $`f_z`$ be the positive first eigenfunction on (−z,z), equal to one at the origin and zero outside. Page 11 compares the weighted Wronskian for nested intervals. It gives $`f_b\ge f_z`$ when $`b\ge z`$. Successive killed semigroups can therefore use the smaller eigenfunction at each interface. Only the initial overlap $`A(v)=\int f_v\,d\pi`$ with the standard normal measure remains.

```math
F(a)\ge A(v)\exp[-I_2(v)]-4\Psi(v),\qquad
1-A(v)\le(1-2\Psi(v))\left(\frac{M_1(v)}{M_2(v)}-1\right).
```

The overlap loss is $`O_K(\delta L\log L)`$ by step 3. For the upper bound keep the true wall on positive log times. Set $`z(s)=u(1+\eta)e^{\delta s}`$, $`b(s)=z(s)(1+e^{-s})^p`$ and $`r(t)=1/M_1(t)`$. Taking the maximum wall on each block and passing to the limit gives

```math
F(a)\le\exp\left[-\int_0^\infty r(b(s))\,ds\right]+E.
```

Up to $`s=\log L`$, replacing b by z costs at most $`r(z(0))\log L=O_K(\delta L\log L)`$ in the exponent. Later, the logarithmic shift is at most $`p e^{-s}`$ and $`|t r'(t)|=O_K(\delta L^2)`$ for $`t\ge z(0)`$. The remaining cost is $`O_K(\delta L)`$. This proves the sharper rate for the integrated transform. The argument does not give that rate for standard centering.

### 5. Why simple centering converges slowly

Two integrations by parts away from zero give the following expansions. In the first integral, replacing the normal factor by one contributes only $`O(\log u)`$ by Mills' inequality.

```math
M_1(u)=\frac{1}{u\phi(u)}\left(1+u^{-2}+O(u^{-4})\right),\qquad
J_1(u)=\frac{\phi(u)}{u}\left(1-2u^{-2}+O(u^{-4})\right).
```

For the second formula, integrate $`\phi(z)(1-z^{-2}+O(z^{-4}))`$ from u to infinity. One inverse-square term comes from the Gaussian tail expansion and one from the inverse mean exit time. Setting $`W=u^2/2`$ gives

```math
-\log I_1(u)=W+\tfrac12\log(4\pi W)+1/W-L+O(W^{-2}).
```

At the standard centered threshold $`W=L-\tfrac12\log(4\pi L)+x`$, the resulting Gumbel argument is

```math
x+\frac{1+x/2-\tfrac14\log(4\pi L)}{L}
+O_K\left(\frac{(\log L)^2}{L^2}\right).
```

This shift explains why the standard centering converges more slowly. The integrated rate retains it automatically. For a wider range of δ, the [earlier comparison of bounds](convergence.png) and [table](limits.csv) illustrate the block estimate from step 3 at fixed Gumbel coordinates. The figure at the top instead compares both calculations at the same physical age.

## Relation to Gaussian last-exit theory

[Karagodin and Lifshits, Theorem 2](https://arxiv.org/abs/2012.03222) analyze a slowly growing straight boundary for a stationary Gaussian process. [Karagodin, Theorem 1](https://arxiv.org/abs/2110.01046) treats a class of nonlinear boundaries. Both obtain Gumbel limits. Here the boundary has two sides and changes shape as δ varies. For fixed positive δ its second-to-first derivative ratio tends to δ in the right tail, outside the decay hypothesis in the nonlinear paper. The derivation above instead uses the finite spring comparison and the Ornstein–Uhlenbeck exit bounds.

This limit concerns fixed strengths and p approaching 1/2. The [original paper](../../paper/noisy-aging-spring.pdf) has a separate exact truncated Gumbel law at p = 1 under a particular relation between the strengths. For H different from 1/2, the reflected Brownian identity used here no longer supplies the needed stationary diffusion. The fractional fluctuation law remains open in this project.

## Reproduce the comparisons

Use the [near-critical dependencies](../critical-limit/requirements.txt) and run from this directory with assertions enabled.

```sh
python curves.py
python overlay.py
python -m unittest discover -s . -p "test_*.py"
python check.py
python plot.py
```

[curves.py](curves.py) computes the finite comparison, which can take several minutes. [overlay.py](overlay.py) draws the figure from the saved [curves.csv](curves.csv). [test_extremes.py](test_extremes.py) uses an independent confluent hypergeometric representation of the eigenfunctions to test their ordering and initial overlap. It checks the sharper bounds at six points along each transition.

[check.py](check.py) evaluates both bounds for three x values and nine δ values, checks the implicit levels at two integration horizons and writes [limits.csv](limits.csv). It works with log age to avoid overflow. The integral stops at 16, with omitted tail at most $`2\Psi(16)/\delta`$ by page 7. The second check uses 18. At the smallest δ, the wall shifts can underflow to zero and the two eigenvalue bounds may coincide to machine precision. The table uses floating-point quadrature and is a diagnostic, not an interval certificate. [plot.py](plot.py) plots the larger absolute distance of the two endpoints from the target at x = 0.
