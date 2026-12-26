# Can vanishing noise still turn a late kick?

[Research draft](fractional-spring.pdf) · [LaTeX](fractional-spring.tex) · [Animation](crossover.gif) · [Main page](../../README.md)

The paper studies the earliest kick age $`T_\delta`$ from which a spring never reverses its motion. All kicks on one realization experience the same random friction. The spring has stiffness $`\exp(-\varepsilon t^p)`$, zero mean friction, and noise driven by fractional Brownian motion with Hurst index $`H`$.

## Three proposed results

**A. Fixed noise.** Hold $`H`$, $`\varepsilon`$ and $`\sigma`$ fixed and positive with $`H<1`$. Write $`\delta=p-H`$, $`L=\log(1/\delta)`$ and $`c=\varepsilon/\sigma`$. For $`\delta`$ tending to zero from above, pages 2–5 propose

```math
\frac{c^2}{2}(1\vee T_\delta)^{2\delta}-b_H\ \xrightarrow{\mathrm{law}}\ G,\qquad
\Pr(G\le x)=\mathcal G(x)=\exp(-e^{-x}).
```

The coefficient of $`\log(2L)`$ in $`b_H`$ vanishes at $`H=0.4`$. The full centering includes a constant involving Pickands’ constant for fractional noise. Page 2 specifies its normalization. The argument requires fixed $`H`$ and gives no uniformity across $`H=1/2`$.

**B. Vanishing noise.** Now tune $`c^2/2=b_H+y+o(1)`$. On the log scale, $`2\delta L\log(1\vee T_\delta)`$ converges to $`\max(G-y,0)`$. If the limiting deterministic bounded mode has a positive last zero $`t_0`$, the atom at zero resolves into a local Gaussian profile of weight $`\mathcal G(y)`$. Equations (4)–(6) give the two statements. The plots show the proposed limits, with the horizontal scales labeled separately.

![Local and logarithmic scales at y equal to zero](two-scales.png)

**C. Critical Brownian median.** Set $`H=1/2`$ and $`c^2/2=b_{1/2}+y_m`$ exactly, where $`y_m=-\log(\log 2)`$. The leading split is 50–50. The refinement on page 9 gives

```math
8\delta L^2\log m_\delta
=\log(4\pi L)-2y_m-4+O\left(\frac{(\log L)^2}{L}\right).
```

The median grows more slowly than for fixed $`y<y_m`$. An unspecified error in the tuning can affect this refinement. [median.csv](median.csv) records the two numerical CDF crossings and the asymptotic term. At $`L=512`$ these give 4.06359 and 4.07294 for the two crossings, compared with 4.03632 for the expansion. These numbers refer to the **scaled log median**.

## What the checks establish

The experiment in [response.py](response.py) cuts the stiffness off at a finite horizon and sets $`p=H`$ to isolate the local response. The infinite-horizon noisy spring at $`p=H`$ oscillates. The finite experiment does not measure the fraction of late paths. It tests how the zero of the bounded mode shifts when the noise is small.

Each row uses 2,048 paths with the same random increments across the three noise strengths. The columns give the root mean square difference between the computed displacement and its linear prediction. The strength labels are $`\sigma t_R^H`$, with $`t_R`$ the truncated deterministic last zero. Units differ across rows.

| H | 0.04 | 0.02 | 0.01 | Mesh change at 0.01 |
|---|---:|---:|---:|---:|
| 0.4 | 0.05942 | 0.01485 | 0.003712 | 0.001201 |
| 0.5 | 0.01388 | 0.00346 | 0.000865 | 0.000129 |
| 0.7 | 0.01456 | 0.00363 | 0.000906 | 0.000010 |

See [response.csv](response.csv) for the sample and covariance-based standard deviations, horizon, grid bias and correlations. The simulation uses 16,384 cells, a paired 8,192-cell grid and a circulant embedding. Mesh sensitivity is largest at $`H=0.4`$.

The Brownian check of the early fraction uses two analytical bounds on the spring probability, evaluated by floating point quadrature. At $`y=0`$ and $`L=48`$ the endpoint estimates are 0.36267 and 0.36396. The target $`1/e`$ is a limit as $`L`$ grows. These numerical evaluations lack directed rounding. The proofs of the fractional extreme-value law and asymptotic independence require independent review.

## Reproduce the results

Run from this directory in a Python 3.12 virtual environment. The tests use the committed CSVs and animation. The following commands also regenerate the outputs.

```sh
python -m pip install -r requirements.txt
python checks.py
python response.py
python median.py
python animate.py
python -m unittest -v
```

| Script | Output |
|---|---|
| [checks.py](checks.py) | Brownian deterministic age and local standard deviation, early-group weight checks, [two-scales.png](two-scales.png) |
| [response.py](response.py) | [response.csv](response.csv), seed 20261226 plus the Hurst index in hundredths |
| [median.py](median.py) | [median.csv](median.csv), using two integration cutoffs |
| [animate.py](animate.py) | [crossover.gif](crossover.gif) from the two limiting CDFs |
| [test_crossover.py](test_crossover.py) | Eight tests covering covariance, the Gaussian response, Brownian quadratures, median and animation |

Build the PDF with pdfLaTeX and the packages listed in [fractional-spring.tex](fractional-spring.tex).

```sh
pdflatex -interaction=nonstopmode -halt-on-error fractional-spring.tex
pdflatex -interaction=nonstopmode -halt-on-error fractional-spring.tex
```

[Earlier Brownian comparison](../critical-limit/README.md) · [Earlier repository snapshot](https://github.com/oyvindar/noisy-aging-spring/tree/alternative/brownian-limit)
