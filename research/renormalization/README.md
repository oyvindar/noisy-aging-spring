# From oscillations to drift

[Paper](renormalizing-the-spring.pdf) · [LaTeX](renormalizing-the-spring.tex) · [Animation](drift.gif) · [Project overview](../../README.md)

The central question is how to follow a weakening spring past its last oscillation. The first calculation renormalizes the two Bessel coefficients. A second calculation matches position and velocity into the drift regime. Adding random friction gives two experiments with different time scales.

| Pages | Calculation | Scope |
|---|---|---|
| 2–3 | Chen–Goldenfeld–Oono amplitude equation and a two-mode error estimate | Slow aging at fixed positive exponent |
| 4–5 | Transition to drift and the deterministic last zero | Weighted displacement and velocity, including the infinite tail |
| 6 | Linear response of the kick threshold | Weak local noise, fractional Brownian motion with $`p>H`$ |
| 7–8 | Mean amplitude equation and log length fluctuations of an already moving spring | Brownian motion, bounded $`\sigma^2t_*`$ |
| 9–10 | Random zero and its first curvature correction | Fixed finite local noise, $`p>H`$ |
| 11–13 | Strong-noise waiting time, a family of limiting boundaries and a Brownian benchmark | Fixed $`p>H`$ as aging slows |

The limiting regimes concern different sequences of parameters. The previous [fractional study](../fractional-crossover/README.md) takes the gap between the exponent and Hurst index to zero. The estimates on pages 11–13 need a fixed positive gap.

## Numerical checks

![First mean coefficient compared with the linear and exponential approximations, and the effect of correcting the kick time on paired Brownian paths](amplitude.png)

**Motion from given initial data.** Define $`L_*=\varepsilon t_*^p`$ by choosing the remaining phase at $`t_*`$ equal to one. In [early.csv](early.csv), both columns are matched at that time. The comparison changes only the amplitude at the early endpoint. At $`p=2`$ and $`L_*=12`$ the relative Frobenius errors are 0.5367 with the bare modes, 0.1803 with the linear correction and 0.00230 with the resummed factor. These are endpoint errors. [layer.csv](layer.csv) reports maximum entry errors on a sampled interval, after dividing displacement errors by $`1+\max(s,0)`$. The reference uses DOP853. Last zeros are found separately by backward integration from 55 and 85.

The [animation](animate.py) selects the reference solution with position 1 and velocity 0 at scaled time zero. It integrates back to −4 for the common initial data. Both approximations then use those data, including the derivative of the WKB amplitude. For [the comparison on page 5](transition.png) the three solutions instead match at zero. These are two separate numerical experiments.

**Brownian amplitudes.** [running.csv](running.csv) compares the mean equation to the two predictions for initial coefficient vector (1, 0). The table columns labeled `C1` and `C2` refer to the components of $`A`$ on page 7. The exponential case admits an exact Bessel propagator. The code evaluates the moving projector on a mesh combining equal phase steps and equal time steps, then applies its frozen exponential. The two mean calculations halve both steps. [amplitude.csv](amplitude.csv) uses 4,096 independent paths at each initial phase for the log length. The mesh difference there refers to the deterministic mean calculation. The reported Kolmogorov distances are empirical comparisons with a specified distribution.

**Kick thresholds.** In [finite.csv](finite.csv), each pair uses the same fractional Brownian increments for the exponential comparison spring and the original spring. Fine increments are summed in pairs for the coarser run. We use circulant embedding, then integrate the flux equations backward with the exact matrix for coefficients frozen at the midpoint. The terminal data are value 1 and flux 0. The code interpolates the last zero and integrates the variation formula on page 9 along the comparison solution.

| Quantity at $`p=2`$, $`H=0.5`$, $`\alpha=0.65`$, $`L_*=48`$ | RMS in scaled time |
|---|---:|
| Finite spring minus exponential comparison | 0.003843 |
| Difference after subtracting the first curvature term | 0.000258 |
| Change in that residual on the coarser mesh | 0.000050 |
| Change in the individual finite spring zero | 0.000372 |

The mesh change of the individual root can exceed the corrected residual. Pairing cancels part of that error. The finite experiment uses 2,048 paths per Hurst index on [−3, 20], with 512 and 256 steps per unit. [gumbel.csv](gumbel.csv) separately checks the exact Brownian law at local noise 2 on [−3, 24] with 4,096 paths and 256 and 128 steps per unit.

![Weak-noise RMS error versus a quadratic reference](weak.png)

**Weak noise.** [brownian.csv](brownian.csv) uses 4,096 paths on [−1.5, 14.5] with 512 and 256 steps per unit. The linear functional of Brownian motion uses the same increments as the motion. At $`p=1`$, the standard deviation of the predicted first-order coefficient is about 0.24591 by quadrature. The sample estimate is 0.24320. The dashed quadratic reference is anchored at the largest simulated noise.

**Strong noise.** [strong.csv](strong.csv) evaluates the finite bounds from page 12 at the median of the limiting squared absolute bridge maximum. These rows evaluate analytical expressions in floating point. They do not simulate rare paths. The general fractional strong-noise result relies on the proof in the draft.

The numerical checks have finite windows, mesh error and sampling error. They cannot certify asymptotic estimates or replace independent review of the arguments.

## Reproduce the results

Use Python 3.12 in a fresh virtual environment. Run these commands from the repository root. The first test run uses the committed CSVs and animation. The remaining commands regenerate them.

```sh
cd research/renormalization
python -m pip install -r requirements.txt
python -m unittest -v
python deterministic.py
python kick.py
python amplitude.py
python finite.py
python strong.py
python figures.py
python animate.py
python -m unittest -v
```

The random seeds are fixed in the scripts. The numerical values can vary slightly with the platform. Numba compiles the propagation loops on first use. To rebuild the paper with a LaTeX installation that includes Latin Modern, microtype and hyperref, run twice from this directory.

```sh
pdflatex -halt-on-error renormalizing-the-spring.tex
pdflatex -halt-on-error renormalizing-the-spring.tex
```

For the original stochastic model see the [first paper](../../paper/noisy-aging-spring.pdf). The exact operator criterion used on page 11 is proved on page 2 of the [Brownian threshold study](../critical-limit/near-critical-kicks.pdf). The [fractional crossover](../fractional-crossover/README.md) and [extreme-value study](../extreme-values/README.md) give the near-critical results and their own reproduction instructions.
