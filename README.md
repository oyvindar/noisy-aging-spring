# A noisy aging spring

The aging spring $x'' + e^{-\varepsilon t^p}x = 0$ stops swinging for every $p > 0$. Give it
friction that is random with mean zero, and it swings forever exactly when $p \le 1/2$, however
weak the noise is.

![Two springs with the same fading stiffness. Without noise the last zero crossing is at t = 90. With random friction the crossings go on.](animations/two-springs.gif)

*Both springs have stiffness $e^{-\sqrt t}$. At the end the stiffness has fallen by a factor
$10^{434}$, and the noisy spring still swings. Every swing is rescaled to the same height; the zero
crossings are exact.*

Proofs: [paper/noisy-aging-spring.pdf](paper/noisy-aging-spring.pdf)

## Results

The equation is $x'' + \sigma \xi(t) x' + e^{-\varepsilon t^p} x = 0$, where $\xi$ is white noise with
mean zero (Stratonovich).

1. **Threshold.** With probability one, every solution has infinitely many zeros if $p \le 1/2$,
   and every nonzero solution has finitely many if $p > 1/2$. For fractional noise with Hurst
   index $H$, the threshold is $p = H$.
2. **Exact law.** Let $p = 1$ and $\sigma^2 = 2\varepsilon$, and kick the spring from $x = 0$ at
   time $t$. The probability that it never turns back is $\exp(-e^{-\varepsilon(t-t^{\ast})})$, where
   $t^{\ast} = (2/\varepsilon)\ln(1/\varepsilon)$ is the threshold of Krisner and Troy. Up to scale,
   minus the logarithm of the smallest singular value of a square complex Gaussian matrix has the
   same law.
3. **Renormalization.** Compared with the rate of aging, the noise has strength
   $g = \sigma^2/(4p\varepsilon t^{p-1})$. It dies out for $p > 1$, stays constant for $p = 1$ and
   grows for $p < 1$. For $p > 1/2$ and small $\varepsilon$, the law for the end of the motion depends
   on the noise strength $g$ there, but not on $p$. The accumulated noise is marginal at $p = 1/2$,
   and that is the threshold.

## Why 1/2?

Up to time $t$ the noise adds up to about $\sigma\sqrt t$, while the logarithm of the stiffness
falls by $\varepsilon t^p$. For $p < 1/2$ the noise wins again and again. For $p = 1/2$ both are of
the order $\sqrt t$, and the rare large values of the noise decide.

The mean of the friction must be exactly zero. If you simulate the equation yourself, read it in
the Stratonovich sense. The Euler–Maruyama scheme treats it as an Itô equation, which adds a mean
friction $\sigma^2/2$, and then the spring stops for every $p$.

## Why the law is exact

![One hundred springs kicked at the threshold. The chance of never turning back starts at 1/e for each of them and ends at 0 or 1, while the average stays at 1/e.](animations/fair-game.gif)

*Kick springs at $t^{\ast}$ and follow, for each one, the chance that it never turns back. This chance
is a fair game (a martingale), so the average stays at $1/e$. In the end it is 0 or 1 for every
spring. So a share $1/e$ of them never turns back.*

## Contents

| File | What it does |
|---|---|
| `paper/` | The note, as LaTeX and PDF |
| `code/aging_spring.py` | Simulates the springs |
| `code/checks.py` | Compares the simulations with the theorems |
| `code/figure.py` | Draws the figure of the note |
| `code/animations.py` | Renders the animations as MP4 and GIF |

## Running

```
pip install -r requirements.txt
python code/checks.py
python code/figure.py
python code/animations.py
```

The checks take about five minutes. The animations need [ffmpeg](https://ffmpeg.org).

## Background

Steven Strogatz asked for a renormalization of the aging spring of
[Krisner and Troy (2026)](https://doi.org/10.3934/dcds.2025102) on 24 December 2026. The springs without
noise are treated by [Corey Leander](https://github.com/coreyman317/aging-spring),
[Almog Yalinewich](https://github.com/bolverk/aging-spring-renormalisation) and
[Christopher D. Long](https://github.com/long-mathematics/aging-oscillators). The link to random
matrices rests on [Ramírez and Rider (2009)](https://doi.org/10.1007/s00220-008-0712-1).

Claude (Anthropic) worked out the proofs and wrote the code and the text. A second AI session
derived the proofs again and tested the theorems with its own code. No person has checked them yet,
and corrections are welcome.

## License

Apache 2.0. See `LICENSE`.
