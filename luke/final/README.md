# Final model: product strength + gold at 15

This folder holds the final model for predicting LoL Worlds 2026 games. It was trained on pre-Worlds games and tested on Worlds.

| File | Contents |
|---|---|
| `Lol_hierarchical_improved.Rmd` | Model selection, final fit, Worlds test and JAGS check |
| `Lol_hierarchical_improved.html` | Knitted output |
| `improve_functions.R` | Data preparation, Laplace fitting and forecasting. The Rmd sources it, so keep it in this folder |

The data is read from `../../data/2026_LoL_esports_match_data_from_OraclesElixir.csv`. Knitting takes about 3 minutes on a 12-core machine, and requires `tidyverse`, `rjags` (with JAGS installed), `coda` and `rmarkdown`.

## Data

- **Leagues:** CBLOL, LCK, LCP, LCS, LEC and LPL. Each team belongs to the league it played in before Worlds.
- **Training:** 2,552 games before the first Worlds game (2026-10-15 18:16:33 UTC). This covers the six leagues plus the First Stand (FST) and MSI international events, and includes 113 cross-league games.
- **Test:** 98 Worlds games, 86 of them cross-league.
- **Data fix:** 12 LPL regional qualifier games are labeled `WLDs` in the source file. They are treated as LPL training games.

## Model

For game $g$, let $y_g = 1$ if Blue wins, and let $m_g$ be Blue's gold lead at 15 minutes, standardized to mean 0 and SD 1 over the training games.

**Strength.** Each league $l$ has a strength $L_l > 0$ and each team $t$ its own strength $T_t > 0$. A team's absolute strength is their product:

$$A_t = L_{l(t)} \times T_t, \qquad \log A_t = \log L_{l(t)} + \log T_t$$

where $l(t)$ is team $t$'s league. Write the strength gap as

$$\Delta_g = \log A_{\text{blue}[g]} - \log A_{\text{red}[g]}$$

**Win outcome.** This is logistic regression with a Blue-side effect $\alpha$:

$$y_g \sim \text{Bernoulli}(p_g), \qquad \text{logit}(p_g) = \alpha + \Delta_g$$

Equivalently, the odds that Blue wins are $e^{\alpha} A_{\text{blue}} / A_{\text{red}}$.

**Margin outcome.** Gold at 15 depends on the same strengths:

$$m_g \sim N(a + b\,\Delta_g,\ \sigma_m^2)$$

$y_g$ and $m_g$ are treated as independent given the parameters. Games without gold at 15 (about 5% of training, nearly all LPL) contribute only $y_g$.

**League strength in regional games.** When both teams are from league $l$, $L_l$ cancels:

$$\Delta_g = (\log L_l + \log T_{\text{blue}}) - (\log L_l + \log T_{\text{red}}) = \log T_{\text{blue}} - \log T_{\text{red}}$$

So regional games inform only team strengths, and league strengths are learned from cross-league games.

**Priors.**

$$
\begin{aligned}
\log L_l &\sim N(0, \sigma_L^2), & \log T_t &\sim N(0, \sigma_T^2)\\
\alpha &\sim N(0, 1), & a &\sim N(0, 1)\\
\sigma_L,\ \sigma_T &\sim N^+(0, 1), & \log b,\ \log \sigma_m &\sim \text{Uniform}(\log 0.02,\ \log 5)
\end{aligned}
$$

$N^+$ is a normal truncated at zero. The prior on $\log b$ forces $b > 0$, so a stronger team is expected to lead in gold.

**Prediction.** A Worlds game's win probability is $\text{logit}^{-1}(\alpha + \Delta_g)$, averaged over the posterior. Gold at 15 is used only for past games, never for the game being predicted.

Only ratios of strengths affect predictions. Reported strengths are therefore rescaled so the geometric mean of the six league strengths is 1.

## How the model was chosen

Candidate changes were compared by forecasting each week from June 1 until Worlds, using only earlier games. This gave 1,018 forecast games, plus a cross-league set of 110 games (71 from those weeks and 39 from EWC). A change was kept only if it lowered BCE on the main set and did not raise it on the cross-league set. Worlds was not used to choose anything.

| Step | BCE, main (1,018) | BCE, cross-league (110) | Kept? |
|---|---|---|---|
| Product model only | 0.6409 | 0.6364 | Baseline |
| + gold at 15 | 0.6359 | 0.5951 | Yes |
| + EWC games (on top) | 0.6362 | 0.5937 | No |
| + series effect (on top) | 0.6429 | 0.6014 | No |

Relative to the product model, gold at 15 changed cross-league BCE by −0.041 (95% bootstrap interval −0.081 to −0.010, resampling series). The change on the main set was −0.005 (−0.012 to +0.002). Neither interval accounts for choosing the best of several variants.

Other variants were tried in separate files and not adopted. With the product model, time decay and first pick did not change Worlds performance detectably. Sequential updating during Worlds did not improve it either.

## Results

**Worlds, 98 games**

| Model | BCE | Brier | Correct |
|---|---|---|---|
| Final model | 0.619 | 0.218 | 61 (62.2%) |
| Product model | 0.629 | 0.222 | 58 (59.2%) |
| Training Blue win rate | 0.683 | 0.245 | 56 (57.1%) |

The final model's BCE is 0.010 lower than the product model's, with a 95% interval of −0.025 to +0.004.

**Posterior estimates (JAGS)**

| Parameter | Median | 95% interval |
|---|---|---|
| $\alpha$ (Blue side) | 0.181 | 0.095 to 0.266 |
| $b$ (gold vs strength) | 0.426 | 0.362 to 0.500 |
| $\sigma_m$ | 0.932 | 0.906 to 0.959 |
| $\sigma_L$ | 0.964 | 0.490 to 1.859 |
| $\sigma_T$ | 0.771 | 0.613 to 0.985 |

For two equal teams, $\alpha = 0.181$ means Blue wins about 54.5% of the time.

**Relative league strength** (geometric mean 1): LCK 3.37, LPL 2.04, LEC 1.01, LCS 0.93, CBLOL 0.47, LCP 0.34.

**Strongest team before Worlds:** Gen.G, with an 84% posterior probability of being strongest. Bilibili Gaming has 10.5% and Hanwha Life Esports 5%.

## Computation

- **Selection:** the many refits for model selection use a Laplace approximation. The variances $\sigma_L$, $\sigma_T$, $b$ and $\sigma_m$ are set to their approximate posterior mode.
- **Final fit:** JAGS uses 4 chains of 8,000 iterations after 2,000 burn-in, thinned by 2. Maximum R-hat was 1.001 and minimum effective sample size about 5,000.
- **Agreement:** JAGS and Laplace gave Worlds BCE of 0.6195 and 0.6191, and both got 61 correct. The largest difference in any game's probability was 0.009.

## Limitations

- **Worlds isn't a fresh test.** Nothing in this model was chosen using Worlds, but earlier variants were scored on Worlds before this one was built.
- **Independence assumption.** The result and gold at 15 are treated as independent given strengths. In reality an early lead affects who wins, so the posterior may be somewhat too certain.
- **Little cross-league data.** Only 113 training games compare leagues, and CBLOL never played LCP or LEC.
- **Overconfidence.** The model expected about 66 correct Worlds predictions and got 61.
