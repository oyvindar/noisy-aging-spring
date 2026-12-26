# A noisy aging spring

Can a spring keep crossing equilibrium as its stiffness fades? This is a stochastic extension of
[Steven Strogatz’s challenge](https://x.com/stevenstrogatz/status/2136298446579757533).
We let the friction fluctuate around zero, so it can supply energy as well as dissipate it.

For stiffness $k(t)=e^{-\varepsilon t^p}$, the frictionless spring crosses equilibrium only finitely
often. Add arbitrarily weak Stratonovich white noise to the friction and **the spring crosses
equilibrium infinitely often almost surely exactly when $p\le 1/2$**. For fractional Brownian
driving, the threshold moves to the Hurst index $H$.

[Read the paper](paper/noisy-aging-spring.pdf) · [LaTeX source](paper/noisy-aging-spring.tex) · [Numerical results](paper/threshold-and-law.png)

![Two springs with the same fading stiffness. The frictionless spring has three simulated crossings. The noisy spring has 24 by time one million.](animations/two-springs.gif)

Both start at rest at $x=1$ with $k(t)=e^{-\sqrt{t}}$. The last observed crossing without noise is
near $t=90.4$. Time is logarithmic. Rescaling the displacement preserves the simulated zero
crossings, marked by ticks. Theorem 1 gives the infinite-time result. [Watch in MP4](animations/two-springs.mp4)

## Why are there two thresholds?

At $p=3/4$ the noise grows stronger on the local aging time scale, yet the spring eventually
stops crossing equilibrium. Two different comparisons explain how this can happen.

Write $L=\varepsilon t^p$ and $\kappa=-k'/k=p\varepsilon t^{p-1}$. For Brownian friction at
fixed $\varepsilon,\sigma>0$ the two measures are

| Time window | Relative noise measure | Change of scaling |
|---|---|---|
| One local aging time $1/\kappa$ | $g=\sigma^2/(4\kappa)\propto t^{1-p}$ | $p=1$ |
| Since the start, relative to the total drop in log stiffness | $h=\sigma^2t/L^2=4pg/L\propto t^{1-2p}$ | $p=1/2$ |

At $p=3/4$, going from $t=1$ to $t=10^4$ multiplies $g$ by ten and divides $h$ by a hundred.
At $p=1/2$, rare large Brownian excursions decide the outcome. Section 3 derives the scaling
laws and Section 4 proves the oscillation threshold, including equality.

![For p equal to three quarters, local noise grows while relative accumulated noise decreases. After a late kick, the speed varies by many orders of magnitude while the weighted speed barely changes.](paper/scales-and-speed.png)

## After the last swing

A kick at time $a$ starts a new solution at $x(a)=0$ with $x'(a)>0$. It turns if its velocity
later reaches zero. For $p>H$, keep the same noise path and vary the kick time. Let $T$ be
the infimum of the kick times for which the spring never turns. This threshold describes a
family of kicks. A particular trajectory can have its last zero later than $T$.

**Every kick strictly after $T$ keeps moving in one direction.** Its speed comes arbitrarily
close to zero and becomes arbitrarily large. In the right panel above, the logarithm crosses
zero when the speed crosses one. The spring keeps moving forward throughout the simulation.

Theorem 5 explains the contrast between velocity and weighted velocity. For
$M(t)=\exp(\sigma B_H(t))$ and $S(t)=\int_0^t M(v)^{-1}\,dv$, almost surely every solution satisfies

$$
x(t)=A+D S(t)+o(1), \qquad M(t)x'(t)=D+o(1).
$$

The bounded solutions form a one-dimensional space with $D=0$. A kick strictly after $T$
has $D>0$. For $T>0$, the bounded solution starting from a kick at $T$ has its last zero there.

## The exact law for kicks

Take Brownian friction, $p=1$ and $\sigma^2=2\varepsilon$. Define
$t^\ast=(2/\varepsilon)\ln(1/\varepsilon)$. For $\varepsilon\le1$, this is a sufficient
deterministic bound from [Krisner and Troy](https://doi.org/10.3934/dcds.2025102).
In the noisy model a kick there avoids a turn forever with probability $1/e$.

For a standard Gumbel variable $G$, Theorem 2 gives

$$
T\ \overset{d}{=}\ \max\{0,t^\ast+G/\varepsilon\}, \qquad
\Pr(T=0)=\exp(-1/\varepsilon^2).
$$

All the probability below zero is placed at zero. For $\varepsilon=1$, that puts about
36.8% of the probability at zero. For $\varepsilon>1$, $t^\ast$ is a negative centering constant.

![A hundred probability paths from a kick at the deterministic bound. The expectation is 1/e. The sample mean fluctuates, and the fraction still moving forward decreases over time.](animations/fair-game.gif)

The animation shows 100 of 100,000 paths. The conditional probability of never turning is a
martingale with expectation $1/e$. The sample mean varies. **Still going** counts paths with
no turn observed by the displayed time. A later turn remains possible. [Watch in MP4](animations/fair-game.mp4)

A separate run followed the same 20,000 kicks at $t^\ast$ for four observation windows.

| Scaled time since the kick | 12 | 16 | 24 | 32 |
|---|---:|---:|---:|---:|
| Still going | 7,362 | 7,311 | 7,299 | 7,299 |

The conditional probability also appears in [Rumanov, Theorem 3, Eq. (2.16)](https://arxiv.org/pdf/1212.5333#page=7).
Section 7 gives the change of variables and the connection to the stochastic Bessel operator
of Ramírez and Rider ([hard edge](https://arxiv.org/abs/0803.2043), [spiking](https://arxiv.org/abs/1506.04988)).
The paper gives a direct martingale proof for the spring.

## Which part is universal?

For $p>1/2$ and small $\varepsilon$, let $t_0$ be the last time the aging rate equals the
frequency, $\kappa(t_0)=\sqrt{k(t_0)}$. As $\varepsilon\to0$, tune $\sigma$ so that
$g(t_0)\to g_0<\infty$. Then the limiting law of $\kappa(t_0)(T-t_0)$ depends only on $g_0$.
It is standard Gumbel when $g_0=1/2$. Holding $\sigma>0$ fixed sends $g(t_0)$ to infinity,
outside Theorem 3.

## How late can a kick still turn back?

[Research draft](research/critical-limit/near-critical-kicks.pdf) · [Two animations and reproducible checks](research/critical-limit/README.md)

Now hold the noise and aging strengths fixed and let $p$ approach $H$ from above.
The spring still has a finite cutoff for kicks, yet the wait can be very long.

![The numerical no-turn estimate rises as the kick gets later. Two orange markers bound the spring probability and put the median between 10 to the 30th and 10 to the 48th power.](research/critical-limit/animations/kick-probability.gif)

For Brownian friction with $p=0.51$ and $\varepsilon=\sigma=1$, the draft bounds the median
cutoff between $10^{30}$ and $10^{48}$ in model units. The teal curve estimates a related Brownian
boundary probability. The orange markers give inequalities for the spring itself.
[Watch in HD](research/critical-limit/animations/kick-probability.mp4) · [See how one noise trace crosses a boundary](research/critical-limit/animations/brownian-rise.gif)

## Model and reproducibility

We interpret $x''+\sigma\xi(t)x'+k(t)x=0$ through the pathwise system

$$
x'=y/M,\qquad y'=-Mkx,\qquad M=\exp(\sigma B_H).
$$

For Brownian motion this is the Stratonovich equation. An Euler–Maruyama implementation
needs the Itô drift correction $+\sigma^2 x'/2$ in the velocity equation. The supplied solver
freezes the midpoint stiffness for a step, then multiplies velocity by $\exp(-\sigma\Delta B)$.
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

## Background and authorship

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
