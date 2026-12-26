# How late can an aging spring turn back?

**Without noise, the cutoff is about 17.8. With unit Brownian friction, the estimated median is near 10³⁸.** Both springs have the same stiffness, with p = 0.51 and ε = 1. Time is measured in model units.

Kick the mass from equilibrium with positive velocity. A turn occurs if the velocity later reaches zero. Vary the kick time on the same noise path. The earliest time from which a kick never turns defines the cutoff T. A particular trajectory can still cross equilibrium after T.

![The no-turn probability rises with the kick time. Two orange markers put every median between ten to the powers 36 and 43.](animations/kick-probability.gif)

[Watch in HD](animations/kick-probability.mp4) · [Still figure](median.png) · [Read the 11-page note](near-critical-kicks.pdf) · [LaTeX source](near-critical-kicks.tex) · [Original paper](../../paper/noisy-aging-spring.pdf)

## How to read the curve

The teal curve estimates the probability that a kick never turns. The orange triangles use independent inequalities for the spring. The shading marks where every median must lie.

| Kick time | Inequality for the spring | Numerical estimate of no turn |
|---|---:|---:|
| 10³⁶ | Below 48.9% | 38.94% |
| 10³⁸ | | 50.27% |
| 10⁴³ | Above 50.4% | 75.55% |

**The median lies between 10³⁶ and 10⁴³.** Pages 6–8 use one-sided sums for the eigenvalue integrals. Keeping only simple Gaussian tail bounds would give the wider range 10³⁰ to 10⁴⁸. The numerical estimate for the base-10 logarithm of the median is 37.95275.

There are two sources of error.

- **Replacing the spring by a Brownian boundary problem.** Page 9 bounds the absolute probability error by 7 × 10⁻⁹ for every age from 10²³ onward and by 3 × 10⁻¹⁵ throughout the median bracket. Across all 91 plotted ages, the largest *numerically observed* effect of shifting the walls was 5.39 × 10⁻⁹, at 10¹⁵. For earlier ages below 10²³ that check only covers the sampled points.
- **Solving and plotting the boundary problem.** The [grid study](ou_check.csv) varies the resolution and time window. The [bridge check](bridge_test.csv) uses an exact law at p = 1. Neither supplies a certified error bound for the p = 0.51 calculation. The animation interpolates between [tabulated values](curve.csv) in log time.

## What changes near the threshold?

Write δ = p − H > 0 for the distance from the oscillation threshold. At fixed positive ε and σ, the note derives this almost-sure growth law as δ decreases to zero.

```math
\delta\log(\max(1,T)) =
\log(\sigma/\varepsilon) + \frac{1}{2}\log\left(2\log(1/\delta)\right) + o(1).
```

The first term balances typical fluctuations with the loss of stiffness. The second comes from extreme rises over many opportunities in logarithmic time. The error controls a scaled logarithm and can still correspond to a large factor in T.

The [extreme-value draft](../extreme-values/README.md) asks how the cutoff fluctuates around this scale for Brownian friction. Related results by [Karagodin and Lifshits](https://arxiv.org/abs/2012.03222) and [Karagodin](https://arxiv.org/abs/2110.01046) address other last-exit boundaries. Page 11 explains the distinction.

## Reproduce the results

Start in this directory with Python 3.12. Use a separate environment for the pinned dependencies. The integer and rational checks need only the standard library. Leave assertions enabled.

```sh
python verify.py
python -m pip install -r requirements.txt
python -m unittest discover -s . -p "test_*.py"
python bounds.py
python ou_check.py
python compare.py
python plot.py
python animate.py
pdflatex -halt-on-error near-critical-kicks.tex
pdflatex -halt-on-error near-critical-kicks.tex
python ../extreme-values/check.py
```

Rendering needs FFmpeg with libx264 and GIF palette filters. Compiling the PDF needs LaTeX with Latin Modern, AMS math and fonts, geometry, graphicx, booktabs, microtype, xcolor and hyperref. The supplied tables and figure let you rebuild the paper and animation without running the solver. Regeneration overwrites the corresponding outputs.

| File | What it checks or produces |
|---|---|
| [verify.py](verify.py) | Checks both pairs of median bounds by directed rounding and rational inequalities. |
| [bounds.py](bounds.py) | Computes the wider bounds using the simple tail estimates on page 7. |
| [ou_check.py](ou_check.py) | Solves the moving-boundary problem and checks convergence of the estimated median. |
| [compare.py](compare.py) | Integrates the frictionless spring backwards and checks the [wall shifts](wall_gaps.csv). |
| [plot.py](plot.py) | Computes the curve, draws the figure and runs the Brownian bridge comparison. |
| [animate.py](animate.py) | Renders the probability curve as a silent MP4 and looping GIF. |
| [test_critical.py](test_critical.py) | Checks the arithmetic, solver, saved tables, cutoff and media. |

## Credit and scope

This research draft follows [Steven Strogatz’s challenge](https://x.com/stevenstrogatz/status/2136298446579757533) and [Øyvind André Roth’s original model](../../README.md). ChatGPT helped develop the arguments, text, code and animation. The model allows friction of either sign and assumes zero mean. The draft has not been independently reviewed and makes no priority claim.
