# A noisy aging spring

Kick a spring that is losing its stiffness. Kick it late enough and it never turns back. **Without noise, late enough means after about 17.8. With random friction, the estimated median is about 10³⁸.**

In this example the stiffness is $`k(t)=e^{-t^{0.51}}`$. Each kick starts the mass at equilibrium with positive velocity. On a given noise path, the earliest time from which a kick never turns is the **cutoff** T. With zero-mean Brownian friction of strength σ = 1, that time varies from one noise path to the next. All times are in model units.

![The estimated chance of never turning reaches 50 percent near ten to the power 38. Orange markers bound the median between ten to the powers 36 and 43.](research/critical-limit/animations/kick-probability.gif)

[Watch in HD](research/critical-limit/animations/kick-probability.mp4) · [Still figure](research/critical-limit/median.png) · [Gumbel limit and proof (PDF)](research/critical-limit/near-critical-kicks.pdf) · [Reproduce the estimates](research/critical-limit/README.md)

The teal curve estimates the chance that a kick never turns. The orange markers put every median of T between **10³⁶ and 10⁴³**. The [research note](research/critical-limit/near-critical-kicks.pdf) derives a **Gumbel limit** for the fluctuations of the rescaled cutoff as the exponent approaches 1/2 from above.

## Why does noise matter?

This is a stochastic extension of [Steven Strogatz’s challenge](https://x.com/stevenstrogatz/status/2136298446579757533). The friction fluctuates in sign, so it can supply energy as well as dissipate it. As the spring weakens, an unusual rise in the accumulated friction can still turn a late kick.

For $`k(t)=e^{-\varepsilon t^p}`$ with $`\varepsilon,p>0`$, the frictionless spring crosses equilibrium only finitely often. With any positive strength of zero-mean Brownian friction, every nontrivial solution crosses infinitely often almost surely exactly when **p ≤ 1/2**. For fractional Brownian driving, the threshold is **p = H**, including equality on the oscillating side.

**The mean friction must be exactly zero for persistent Brownian oscillations.** Adding any nonzero constant friction, positive or negative, gives only finitely many zeros for every $`p>0`$ (Section 7). Zero mean alone does not guarantee oscillations. In the opening example $`p=0.51`$ is just above the threshold, so the cutoff is finite almost surely.

[Read the paper](paper/noisy-aging-spring.pdf) · [LaTeX source](paper/noisy-aging-spring.tex) · [Numerical results](paper/threshold-and-law.png)

![Two springs with the same fading stiffness. The frictionless spring has three simulated crossings. The noisy spring has 24 by time one million.](animations/two-springs.gif)

Both start at rest at $`x=1`$ with $`k(t)=e^{-\sqrt{t}}`$. The last observed crossing without noise is
near $`t=90.4`$. Time is logarithmic. Rescaling the displacement preserves the simulated zero
crossings, marked by ticks. Theorem 1 gives the infinite-time result. [Watch in MP4](animations/two-springs.mp4)

## Renormalization and the two thresholds

Under a change of time $`t=\lambda r`$, stiffness becomes $`\lambda^2\exp(-\varepsilon\lambda^p r^p)`$ and the integrated noise scales in law by $`\lambda^H`$. The ratio of the coefficients in the two exponents changes according to

```math
c=\frac{\varepsilon}{\sigma}
\quad\longmapsto\quad c\,\lambda^{p-H}.
```

At $`p=H`$ the ratio stays fixed. Just above it, the ratio grows so slowly that the noise gets many chances to make an exceptional excursion. For Brownian friction, write $`\delta=p-1/2`$ and $`L=\log(1/\delta)`$. With both strengths fixed and positive, the [proof on pages 11–12](research/critical-limit/near-critical-kicks.pdf) gives, as δ decreases to zero,

```math
\frac{c^2}{2}\max(1,T)^{2\delta}-L+\frac12\log(4\pi L)
\ \xrightarrow{\mathrm{law}}\ \mathrm{Gumbel}(0,1).
```

### Does the limit explain the curve?

Near the Brownian threshold the chance of never turning is approximately $`\exp[-I_1(ca^\delta)]`$ for a kick at time a. The integral $`I_1`$ integrates an estimate of the exit rate over logarithmic time. It uses only the model parameters.

![The dashed formula follows the numerical curve at p equal to 0.51. The largest sampled differences fall from 2.68 to 1.20 to 0.55 percentage points.](research/extreme-values/comparison.png)

Across 91 sampled ages per curve, the largest absolute differences from the numerical solution were **2.68 percentage points at p = 0.51**, 1.20 at p = 0.503 and 0.55 at p = 0.501. At p = 0.51, the formula puts the median at about $`10^{38.37}`$, compared with $`10^{37.95}`$ from the solver. [See the calculation and its limits](research/extreme-values/README.md).

### Local noise and long-term oscillations

At $`p=3/4`$ the noise grows stronger on the local aging time scale, yet the spring eventually
stops crossing equilibrium. Two different comparisons explain how this can happen.

Write $`Q=\varepsilon t^p`$ and $`\kappa=-k'/k=p\varepsilon t^{p-1}`$. For Brownian friction at
fixed $`\varepsilon,\sigma>0`$ the two measures are

| Time window | Relative noise measure | Change of scaling |
|---|---|---|
| One local aging time $`1/\kappa`$ | $`g=\sigma^2/(4\kappa)\propto t^{1-p}`$ | $`p=1`$ |
| Since the start, relative to the total drop in log stiffness | $`h=\sigma^2t/Q^2=4pg/Q\propto t^{1-2p}`$ | $`p=1/2`$ |

At $`p=3/4`$, going from $`t=1`$ to $`t=10^4`$ multiplies $`g`$ by ten and divides $`h`$ by a hundred.
At $`p=1/2`$, rare large Brownian excursions decide the outcome. Section 3 derives the scaling
laws and Section 4 proves the oscillation threshold, including equality.

![For p equal to three quarters, local noise grows while relative accumulated noise decreases. After a late kick, the speed varies by many orders of magnitude while the weighted speed barely changes.](paper/scales-and-speed.png)

## After the last swing

A kick at time $`a`$ starts a new solution at $`x(a)=0`$ with $`x'(a)>0`$. It turns if its velocity
later reaches zero. For $`p>H`$, keep the same noise path and vary the kick time. Let $`T`$ be
the infimum of the kick times for which the spring never turns. This threshold describes a
family of kicks. A particular trajectory can have its last zero later than $`T`$.

**Every kick strictly after $`T`$ keeps moving in one direction.** Its speed comes arbitrarily
close to zero and becomes arbitrarily large. In the right panel above, the logarithm crosses
zero when the speed crosses one. The spring keeps moving forward throughout the simulation.

Theorem 5 explains the contrast between velocity and weighted velocity. For
$`M(t)=\exp(\sigma B_H(t))`$ and $`S(t)=\int_0^t M(v)^{-1}\,dv`$, almost surely every solution satisfies

```math
x(t)=A+D S(t)+o(1), \qquad M(t)x'(t)=D+o(1).
```

The bounded solutions form a one-dimensional space with $`D=0`$. A kick strictly after $`T`$
has $`D>0`$. For $`T>0`$, the bounded solution starting from a kick at $`T`$ has its last zero there.

## The exact law for kicks

Take Brownian friction, $`p=1`$ and $`\sigma^2=2\varepsilon`$. Define $`t_*=(2/\varepsilon)\ln(1/\varepsilon)`$. For $`\varepsilon\le1`$, this is a sufficient
deterministic bound from [Krisner and Troy](https://doi.org/10.3934/dcds.2025102).
In the noisy model a kick there avoids a turn forever with probability $`1/e`$.

Theorem 2 gives the following exact distribution for every $`a\ge 0`$.

```math
\Pr(T\le a)=\exp\left(-\frac{e^{-\varepsilon a}}{\varepsilon^2}\right),
\qquad
\Pr(T=0)=\exp\left(-\frac{1}{\varepsilon^2}\right).
```

Equivalently, take a standard Gumbel variable $`G`$ and set $`T=\max(0,t_*+G/\varepsilon)`$ in distribution.
All the probability below zero is placed at zero. For $`\varepsilon=1`$, that puts about
36.8% of the probability at zero. For $`\varepsilon>1`$, $`t_*`$ is a negative centering constant.

![A hundred probability paths from a kick at the deterministic bound. The expectation is 1/e. The sample mean fluctuates, and the fraction still moving forward decreases over time.](animations/fair-game.gif)

The animation shows 100 of 100,000 paths. The conditional probability of never turning is a
martingale with expectation $`1/e`$. The sample mean varies. **Still going** counts paths with
no turn observed by the displayed time. A later turn remains possible. [Watch in MP4](animations/fair-game.mp4)

A separate run followed the same 20,000 kicks at $`t_*`$ for four observation windows.

| Scaled time since the kick | 12 | 16 | 24 | 32 |
|---|---:|---:|---:|---:|
| Still going | 7,362 | 7,311 | 7,299 | 7,299 |

The conditional probability also appears in [Rumanov, Theorem 3, Eq. (2.16)](https://arxiv.org/pdf/1212.5333#page=7).
Section 7 gives the change of variables and the connection to the stochastic Bessel operator
of Ramírez and Rider ([hard edge](https://arxiv.org/abs/0803.2043), [spiking](https://arxiv.org/abs/1506.04988)).
The paper gives a direct martingale proof for the spring.

## Which part is universal?

For $`p>1/2`$ and small $`\varepsilon`$, let $`t_0`$ be the last time the aging rate equals the
frequency, $`\kappa(t_0)=\sqrt{k(t_0)}`$. As $`\varepsilon\to0`$, tune $`\sigma`$ so that
$`g(t_0)\to g_0<\infty`$. Then the limiting law of $`\kappa(t_0)(T-t_0)`$ depends only on $`g_0`$.
It is standard Gumbel when $`g_0=1/2`$. Holding $`\sigma>0`$ fixed sends $`g(t_0)`$ to infinity,
outside Theorem 3.

## Model and reproducibility

We interpret $`x''+\sigma\xi(t)x'+k(t)x=0`$ through the pathwise system

```math
x'=y/M,\qquad y'=-Mkx,\qquad M=\exp(\sigma B_H).
```

For Brownian motion this is the Stratonovich equation. An Euler–Maruyama implementation
needs the Itô drift correction $`+\sigma^2 x'/2`$ in the velocity equation. The supplied solver
freezes the midpoint stiffness for a step, then multiplies velocity by $`\exp(-\sigma\Delta B)`$.
The simulations use Brownian noise. The statements for other Hurst indices rely on the proofs.

Run the tests and experiments from the repository root with Python. The animations require
[FFmpeg](https://ffmpeg.org) with libx264. The full Monte Carlo checks can take several minutes.

```sh
python -m pip install -r requirements.txt
python -m unittest discover -s code -p "test_*.py"
python code/checks.py
python code/figure.py
python code/animations.py
```

To rebuild the paper with a LaTeX installation, run

```sh
cd paper
pdflatex noisy-aging-spring.tex
pdflatex noisy-aging-spring.tex
```

The opening animation uses a separate Brownian boundary calculation. Throughout the median bracket, replacing the spring by that boundary changes the exact probability by less than $`3\times10^{-15}`$ (page 9). Numerical discretization, interpolation and the integrated-rate approximation have separate errors.

For the near-critical and extreme-value calculations, follow the [research setup](research/critical-limit/README.md#reproduce-the-results), which also installs SciPy.

## Background and authorship

Related last-exit results include [Karagodin and Lifshits on linear boundaries](https://arxiv.org/abs/2012.03222) and [Karagodin on nonlinear boundaries](https://arxiv.org/abs/2110.01046). The spring leads to a two-sided boundary whose shape changes with the exponent. The [extreme-value analysis](research/extreme-values/README.md) explains why it needs its own argument.

[Strogatz’s invitation](https://x.com/stevenstrogatz/status/2136297770785083759) and
[follow-up on WKB](https://x.com/stevenstrogatz/status/2136321713956667539) give the context.
For the deterministic problem, see [Corey Leander](https://github.com/coreyman317/aging-spring),
[Almog Yalinewich](https://github.com/bolverk/aging-spring-renormalisation) and
[Christopher D. Long](https://github.com/long-mathematics/aging-oscillators).

Claude (Anthropic) proposed the stochastic variation and drafted the original proofs, text
and code. A second AI session independently examined the proofs and simulations. ChatGPT
(OpenAI) helped revise the arguments, add Section 5, check references and regenerate the
experiments and illustrations. This draft has not been peer reviewed. Corrections are welcome.

[Apache License 2.0](LICENSE)
