# A noisy aging spring

**Can vanishing noise still turn a late kick?** Kick a weakening spring from equilibrium with positive velocity. On each realization of random friction, vary the kick time. Call the earliest age from which the spring never turns back the **cutoff** $`T`$.

What if the noise fades as the spring approaches its oscillation threshold? Our draft predicts that the cutoff stays near its deterministic value on some paths and escapes to arbitrarily late ages on others. In the Brownian example below, the limiting split is **36.8% near the deterministic age and 63.2% much later**.

[Read the 12-page draft](research/fractional-crossover/fractional-spring.pdf) · [Reproduce the checks](research/fractional-crossover/README.md) · [Earlier Brownian version](https://github.com/oyvindar/noisy-aging-spring/tree/alternative/brownian-limit)

![Two limiting probability curves. At y equal to zero, 36.8 percent of cutoffs stay near the deterministic age. Increasing y raises that share past 50 percent and changes the scale of the median.](research/fractional-crossover/crossover.gif)

The animation plots the proposed limiting formulas as the noise parameter $`y`$ changes. The left panel resolves the early group. The right panel puts that group at zero and shows the rest on a logarithmic time scale. Both panels show the probability that a kick at age $`a`$ never turns. [Still figure at y = 0](research/fractional-crossover/two-scales.png)

## Why can such weak noise matter?

As the spring approaches the oscillation threshold it has an enormous number of chances to experience a rare rise in accumulated friction. That rise can still reverse a kick long after the stiffness has become tiny.

Take zero-mean Brownian friction of strength $`\sigma`$ and stiffness $`k(t)=\exp(-t^{1/2+\delta})`$. Let $`\delta`$ decrease to zero and choose the noise strength by

```math
L=\log(1/\delta),\qquad
\frac{1}{2\sigma^2}=L-\frac{1}{2}\log(4\pi L)+y .
```

At $`y=0`$, the predicted share of paths near the deterministic cutoff is $`1/e`$. The deterministic reference at $`p=1/2`$ is about **21.27**. In this example the first quartile approaches 21.27 while the median diverges. The split depends on the tuning.

| Question | Proposed result | Draft |
|---|---|---|
| What if the noise has memory? | At fixed noise strength and Hurst index $`H`$, the rescaled cutoff approaches a Gumbel law as $`p`$ approaches $`H`$ from above. The centering depends on $`H`$. | pp. 2–5 |
| What if the noise vanishes too? | With the specified tuning, a fraction $`\exp(-e^{-y})`$ stays near a positive deterministic cutoff. Its local fluctuations are Gaussian. | pp. 5–7 |
| What happens at a 50–50 split? | At the exact Brownian tuning $`y=-\log(\log 2)`$ the median still diverges, on a slower scale. | pp. 8–10 |

The note gives proposed proofs and tests. **It has not been independently reviewed.** Simulations on 2,048 paths for each of $`H=0.4,0.5,0.7`$ test the local response over a finite time interval. Halving the noise reduced the root mean square error by roughly a factor of four. The long-time limit for fractional noise rests on the argument in the draft. [Data and limitations](research/fractional-crossover/README.md)

## The spring and the earlier results

The model uses fractional Brownian motion $`B_H`$, zero mean friction and the pathwise equations

```math
M(t)=e^{\sigma B_H(t)},\qquad k(t)=e^{-\varepsilon t^p},\qquad
x'=v/M,\qquad v'=-Mkx.
```

Here $`v`$ is weighted velocity. For $`H=1/2`$ this is the Stratonovich interpretation. For fixed positive strengths the oscillation boundary is $`p=H`$. The cutoff concerns a family of kicks on a common noise path. A single trajectory can have a later last zero.

| Earlier work | What to look for |
|---|---|
| [Original paper](paper/noisy-aging-spring.pdf) · [Oscillation animation](animations/two-springs.mp4) | The oscillation boundary, long-time motion and an exact distribution for a special exponential spring. |
| [Brownian cutoff study](research/critical-limit/README.md) · [Probability animation](research/critical-limit/animations/kick-probability.mp4) | At fixed $`p=0.51`$ and $`\varepsilon=\sigma=1`$, the estimated median is near $`10^{38}`$. Without noise the cutoff is about 17.8. This uses different parameters from the example above. |
| [Extreme-value calculations](research/extreme-values/README.md) | How closely the integrated exit formula follows the numerical Brownian boundary solution. |

The [alternative/brownian-limit branch](https://github.com/oyvindar/noisy-aging-spring/tree/alternative/brownian-limit) preserves the previous front page, code, PDFs and animations at [3379764](https://github.com/oyvindar/noisy-aging-spring/commit/33797645e393c506d9cdb7141893b5b919aec141). The original files remain available on `main`.

## Run the new checks

From the repository root, in a Python 3.12 virtual environment, run

```sh
cd research/fractional-crossover
python -m pip install -r requirements.txt
python -m unittest -v
```

See the [reproduction guide](research/fractional-crossover/README.md#reproduce-the-results) for the simulation, quadrature, animation and LaTeX commands.

## Background and credit

This project grew out of [Steven Strogatz’s challenge](https://x.com/stevenstrogatz/status/2136298446579757533) and his [follow-up on WKB](https://x.com/stevenstrogatz/status/2136321713956667539). Related deterministic work includes [Corey Leander](https://github.com/coreyman317/aging-spring), [Almog Yalinewich](https://github.com/bolverk/aging-spring-renormalisation) and [Christopher D. Long](https://github.com/long-mathematics/aging-oscillators).

The fractional argument uses [Dębicki, Hashorva and Ji](https://arxiv.org/abs/1405.2952) for extremes on a fixed interval and [Li and Shao](https://doi.org/10.1007/s004400100176) for Gaussian comparison. Related last-exit results include [Karagodin and Lifshits](https://arxiv.org/abs/2012.03222) and [Karagodin](https://arxiv.org/abs/2110.01046).

Øyvind André Roth developed this project with AI assistance. Claude (Anthropic) proposed the stochastic variation and drafted the original proofs, text and code. A second AI session examined the original arguments and simulations. ChatGPT (OpenAI) helped revise the earlier study and develop the fractional and crossover arguments, code and illustrations. Mathematical review and corrections are welcome.

[Apache License 2.0](LICENSE)
