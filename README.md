# Renormalizing the aging spring

**What happens when a spring weakens so fast that it cannot finish another oscillation?** The mass eventually drifts at nearly constant velocity. In the example below, leading WKB puts it on the wrong side of equilibrium. Renormalizing the two oscillation amplitudes and matching through the transition tracks the drift.

[Read the 13-page research draft](research/renormalization/renormalizing-the-spring.pdf) · [Reproduce the calculations](research/renormalization/README.md) · [Strogatz’s question](https://x.com/stevenstrogatz/status/2136298446579757533)

![A spring oscillates more and more slowly. The direct solution and the corrected approximation cross zero and drift to the left. Leading WKB bends up and leaves the plot.](research/renormalization/drift.gif)

All three curves start with the same position and velocity. At the right edge the direct solution gives **−1.086**, the matched approximation **−1.094** and leading WKB **+5.324**. [Still figure](research/renormalization/drift.png) · [Code](research/renormalization/animate.py)

## 1. Renormalize the oscillations

Start with the frictionless equation and count the radians of phase remaining.

```math
x''+\omega(t)^2 x=0,\qquad \omega(t)=e^{-\varepsilon t^p/2},\qquad z(t)=\int_t^\infty\omega(v)\,dv .
```

Use $`z(t_*)=1`$ to set the reference time. Write $`\omega_*=\omega(t_*)`$ and $`L_*=\varepsilon t_*^p`$. For slow aging at fixed $`p>0`$, a small change in the two Bessel coefficients accumulates over many cycles. Splitting that growing term at an arbitrary matching point and requiring independence of that point gives the [Chen–Goldenfeld–Oono](https://arxiv.org/abs/hep-th/9506161) amplitude equation on page 2.

```math
r=\log z,\qquad b=\frac{z}{2\omega}\frac{d}{dt}(\varepsilon t^p)-1,\qquad
\frac{dC}{dr}=-\frac{b}{2}C,\qquad C(r)=\sqrt{\frac{z\omega_*}{\omega}}\,C_*.
```

Here $`C_*`$ is the coefficient vector when $`z=1`$, or equivalently $`r=0`$. The same factor follows from a classical change of dependent variable. The draft separates the perturbative RG step from the estimates needed to control its error.

## 2. Continue past WKB

As the remaining phase approaches one radian, the frequency changes appreciably during a cycle. Set $`s=\omega_*(t-t_*)`$. The leading transition equation is $`x_{ss}+e^{-2s}x=0`$. The first correction accounts for curvature in the log stiffness. Pages 3–5 derive a uniform $`O(L_*^{-2})`$ estimate for the weighted state, including the limiting velocity. The allowed absolute displacement error grows linearly at late times.

For $`p=2`$ and $`L_*=80`$, the largest weighted error sampled across two independent initial conditions fell from **0.0478 to 0.00203**. [Figure](research/renormalization/transition.png) · [Data](research/renormalization/layer.csv)

## 3. Add random friction

A spring set moving long ago can already feel the noise while a fresh kick still behaves almost deterministically. To see why, give the spring **zero mean friction** and use fractional Brownian motion $`B_H`$ with strength $`\sigma`$.

```math
M=e^{\sigma B_H(t)},\qquad x'=y/M,\qquad y'=-M\omega^2 x .
```

This continuous system fixes the noise convention. For Brownian motion it corresponds to Stratonovich friction.

- **Follow one moving spring.** With Brownian noise the cumulative scale is $`\tau_*=\sigma^2t_*`$. After removing the deterministic evolution, a second RG calculation gives the leading mean coefficient vector $`e^{\tau_*/4}A(0)`$ for bounded $`\tau_*`$. Pages 7–8 also derive a Gaussian limit for the log length of that vector on individual paths.
- **Kick the spring at different ages.** Start at equilibrium with positive velocity on the same friction path. For $`p>H`$, let $`T`$ be the earliest age from which a kick never reverses. The strength over one local time unit is $`\alpha=\sigma/\omega_*^H`$. In the Brownian case $`\tau_*=(\omega_*t_*)\alpha^2`$, so $`\tau_*`$ can stay finite and positive as $`\alpha`$ goes to zero.

| Local noise | What happens to the kick threshold? | Draft |
|---|---|---|
| Weak | A Gaussian fluctuation shifts the deterministic threshold. | p. 6 |
| Finite | A random last zero sets the threshold. A curvature correction improves the approximation on paired paths. | pp. 9–10 |
| Strong | The waiting time can be so long that the full stiffness profile matters. For exponential aging and Brownian friction the limit involves a Brownian bridge. | pp. 11–13 |

[See the numerical comparisons and grid checks](research/renormalization/README.md#numerical-checks). This is an AI-assisted working draft awaiting independent mathematical review.

## 4. When do extreme events matter?

At $`p=0.51`$ and $`\varepsilon=1`$, kicks stop turning after about **17.8** without noise. With unit Brownian friction, the estimated median threshold is about **10³⁸**. Approaching the oscillation boundary $`p=H`$ at fixed strengths gives rare fluctuations many chances to reverse a kick. This asks a different limiting question from slowing the aging at fixed exponent.

| Study | Main question |
|---|---|
| [Original paper](paper/noisy-aging-spring.pdf) · [Animation](animations/two-springs.mp4) | Where is the oscillation boundary? When does an exact Gumbel law appear? |
| [Brownian threshold](research/critical-limit/README.md) · [Probability animation](research/critical-limit/animations/kick-probability.mp4) | Why can the median move by 37 orders of magnitude? |
| [Extreme values](research/extreme-values/README.md) | How well does the integrated exit formula explain the finite probability curve? |
| [Fractional crossover](research/fractional-crossover/README.md) · [Animation](research/fractional-crossover/crossover.gif) | Can vanishing noise leave some thresholds near the deterministic age and send others to much later times? |

All studies remain on `main`. The [fractional](https://github.com/oyvindar/noisy-aging-spring/tree/alternative/fractional-crossover) and [Brownian](https://github.com/oyvindar/noisy-aging-spring/tree/alternative/brownian-limit) branches preserve the two previous versions.

## Run the checks

In a Python 3.12 virtual environment, start at the repository root.

```sh
cd research/renormalization
python -m pip install -r requirements.txt
python -m unittest -v
```

The [reproduction guide](research/renormalization/README.md#reproduce-the-results) includes commands to regenerate the data, animation, figures and paper.

## Background and credit

This project grew out of [Steven Strogatz’s challenge](https://x.com/stevenstrogatz/status/2136298446579757533) and his [follow-up on WKB](https://x.com/stevenstrogatz/status/2136321713956667539). Related deterministic work includes [Corey Leander](https://github.com/coreyman317/aging-spring), [Almog Yalinewich](https://github.com/bolverk/aging-spring-renormalisation) and [Christopher D. Long](https://github.com/long-mathematics/aging-oscillators).

The fractional argument uses [Dębicki, Hashorva and Ji](https://arxiv.org/abs/1405.2952) for extremes on a fixed interval and [Li and Shao](https://doi.org/10.1007/s004400100176) for Gaussian comparison. Related last-exit results include [Karagodin and Lifshits](https://arxiv.org/abs/2012.03222) and [Karagodin](https://arxiv.org/abs/2110.01046).

Øyvind André Roth developed this project with AI assistance. Claude (Anthropic) proposed the stochastic variation and drafted the original proofs, text and code. A second AI session examined the original arguments and simulations. ChatGPT (OpenAI) helped revise the earlier study and develop the fractional crossover and renormalization arguments, code and illustrations. Mathematical review and corrections are welcome.

[Apache License 2.0](LICENSE)
