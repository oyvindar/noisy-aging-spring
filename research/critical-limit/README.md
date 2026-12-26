# How late can an aging spring turn back?

[Read the nine-page research draft](near-critical-kicks.pdf) · [LaTeX source](near-critical-kicks.tex) · [Original paper](../../paper/noisy-aging-spring.pdf)

Kick the mass from equilibrium with positive velocity. How late must you kick for it to keep moving forward forever? Imagine repeating the experiment at different starting times **on the same noise path**. The earliest kick that never turns defines the cutoff $T$. A single trajectory can cross equilibrium after that cutoff.

This working paper is an AI-assisted extension of [the noisy aging spring](../../README.md). It has not been independently reviewed.

## One trace, two kick times

![As an example Brownian rise unfolds, it exceeds the orange boundary for age 10 to the 30th power. No crossing of the higher dashed blue curve appears during the displayed interval.](animations/brownian-rise.gif)

[Watch in HD](animations/brownian-rise.mp4) · [Animation source](animate.py)

The teal trace measures how far Brownian motion has risen from its running minimum, in units of its typical size. The later kick faces a higher boundary. A sufficiently large rise can force the spring to turn. Pages 2–3 explain how the rise enters the exact test for the spring.

The animation reuses one standardized trace to compare two boundary problems. It illustrates their distributions. The two curves do not simulate two physical kicks on one underlying path. The example uses seed 193, selected to show a crossing. Short excursions between samples and future excursions beyond the window can be missed.

## A numerical estimate and two bounds

![The estimated probability of never turning rises as the kick gets later. Orange markers bound the actual spring probability. Shading shows the resulting bounds on the median.](animations/kick-probability.gif)

[Watch in HD](animations/kick-probability.mp4) · [Still figure](median.png) · [Numerical curve](curve.csv)

Take $p=0.51$ with standard Brownian friction, $\varepsilon=\sigma=1$. Time is in model units.

| Age at kick | No-turn probability for the spring | Numerical boundary estimate |
|---|---:|---:|
| $10^{30}$ | Below 41.2% | 11.46% |
| $10^{48}$ | Above 55% | 91.01% |

The two inequalities put **every median of the spring cutoff between $10^{30}$ and $10^{48}$**. These are bounds on the median, not on every path. The associated boundary problem has an estimated median near $10^{38}$. The teal curve solves that boundary problem numerically. Pages 6–8 give a separate derivation of the bounds for the spring.

## What changes close to the threshold?

Write $\delta=p-H>0$ for the distance to the oscillation threshold. At fixed $\varepsilon,\sigma>0$ the note derives the following almost-sure growth law as $\delta$ decreases to zero.

$$
\delta\log(\max(1,T)) =
\log(\sigma/\varepsilon) + \frac{1}{2}\log\left(2\log(1/\delta)\right) + o(1).
$$

A balance based only on a typical noise fluctuation misses the second term. In logarithmic time the boundary rises slowly, giving the noise many chances to exceed it. The estimate controls the growth of the logarithm of the cutoff. It does not give a relative error bound for $T$.

## Reproduce the results

Start in this directory with Python 3.12. The exact arithmetic checks use the standard library alone. Leave Python assertions enabled. Use a separate virtual environment for the pinned numerical dependencies.

~~~sh
python verify.py
python -m pip install -r requirements.txt
python -m unittest discover -s . -p "test_*.py"
python bounds.py
python ou_check.py
python plot.py
python animate.py
pdflatex -halt-on-error near-critical-kicks.tex
pdflatex -halt-on-error near-critical-kicks.tex
~~~

Rendering needs FFmpeg with libx264 and GIF palette filters. Compiling the PDF needs LaTeX with Latin Modern, AMS math and fonts, geometry, graphicx, booktabs, microtype, xcolor and hyperref. The supplied figure and tables let you build the paper or animations without rerunning the solver.

| File | What it checks or produces |
|---|---|
| [verify.py](verify.py) | Verifies the numerical margins in the two finite examples with rational inequalities. The proof arguments require separate review. |
| [bounds.py](bounds.py) | Evaluates the conservative inequalities from pages 6–7 in floating point. |
| [ou_check.py](ou_check.py) | Solves the moving-boundary problem and records the [grid refinement study](ou_check.csv). |
| [plot.py](plot.py) | Regenerates the curve and figure, and checks the solver against the [exact Brownian bridge law](bridge_test.csv) for $p=1$. |
| [animate.py](animate.py) | Generates two silent MP4s and looping GIFs. |
| [test_critical.py](test_critical.py) | Checks the probabilities, reference solutions, sample trace, saved data and animation files. |

The regeneration commands overwrite their own tables and media. The PDF tables report the published parameter choices. The numerical solution has finite-window and discretization errors.

## Credit and scope

This note follows [Steven Strogatz’s challenge](https://x.com/stevenstrogatz/status/2136298446579757533) and [Øyvind André Roth’s original model](../../README.md). ChatGPT helped develop the proof arguments, text, code and animations. The model permits friction of either sign. No laboratory time scale or priority claim is implied.
