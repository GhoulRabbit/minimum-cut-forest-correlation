# A quadratic minimum-cut bound for negative correlation in random spanning forests

Zirun Nie · Qiuzhen College, Tsinghua University · Version 2.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/minimum-cut-forest-correlation/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/minimum-cut-forest-correlation/) · [Version 2.0](https://github.com/GhoulRabbit/minimum-cut-forest-correlation/tree/v2.0) · [Version 1.0](https://github.com/GhoulRabbit/minimum-cut-forest-correlation/tree/v1.0)

We prove the weighted negative correlation conjecture for unrooted spanning forests on n vertices when the minimum cut has weight at least C n², uniformly over all weight ratios. A nonnegative polynomial of degree at most n − 2 approximates the normalized negative covariance with relative error O(n√t) for effective resistance diameter t ≤ c/n². Two subdivided chains give a matching lower bound. In terms of minimum-cut weight κ, the relative error is O(n/√κ) in the stated range, also sharp.

## Problem and results

Can the large-fugacity threshold for negative edge correlation in weighted random spanning forests be chosen uniformly over all ratios of conductances? How does the relative error of a nonnegative approximation depend on the minimum cut and the effective resistance diameter, even when many leading transfer-current terms vanish?

Theorem 1.1 proves the weighted negative correlation inequality of Grimmett and Winkler (1.7), also Kahn and Neiman’s Conjecture 10, when κ ≥ C n². Two distinct edges are strictly negatively correlated exactly when they lie on a common cycle of the positive support. The problem appears in Bauerschmidt and Helmuth’s ICM 2022 survey, p. 4003, (5.5).

Theorem 1.2 approximates the normalized negative covariance by a nonnegative resolvent and its truncation through degree n − 2. With weights c/t, a resistance diameter at most one for c gives relative error O(n√t) for t ≤ c₀/n². A minimum cut at least n − 1 for c gives relative error O(√(nt)) for t ≤ c₀/n.

Proposition 10.1 gives a five-vertex example with relative error √t/5 + O(t). Theorem 1.3 compares two subdivisions of a layered network. The lower bound for the relative error is of order n√t, or n/√κ in terms of the minimum cut of the actual weights. Corollary 1.4 gives matching examples for every n ≥ 6 and each prescribed minimum cut or resistance diameter in the corresponding range.

The arbitrary-weight conjecture remains open. The proof uses a resistance identity for two-component forests, two electrical networks, Wick products in every degree and an estimate for one-step and two-step transitions with a shared endpoint.

Version 2.0 removes the logarithmic factors from the minimum-cut condition and the approximation error in version 1.0. Section 9 retains cross terms of two electrical currents and sums them with the energy identity.

## 随机生成森林边负相关的二次最小割界

在 n 个顶点的加权无根生成森林中，如果每个非平凡割的总权重至少为 C n²，则任意两条不同边的协方差非正。严格负相关恰好发生在两边同属正权支撑图的一个圈时。Bauerschmidt 和 Helmuth 在 2022 年国际数学家大会论文集第 4003 页式 (5.5) 列出了这条问题。前人的一般图大逸度定理先固定权比，本稿允许权比任意改变。对实际边权的有效电阻直径 t ≤ c/n²，非负系数多项式近似的相对误差为 O(n√t)，两族分层图达到同阶。按实际最小割权重 κ 衡量，在上述范围内上界为 O(n/√κ)，两族图的下界同阶。推论 1.4 对每个 n ≥ 6 及范围内任一指定的最小割权重或电阻直径给出同阶例子。第二版在第 9 节证明了消去首版对数因子所需的双电流估计。一般权重下的原猜想仍待解决。

## Problem sources and related work

- [Grimmett and Winkler, Negative association in uniform forests and connected graphs, Conjecture 1.1 and equation (1.7)](https://arxiv.org/abs/math/0302185v3)
- [Kahn and Neiman, Negative correlation and log-concavity, Conjecture 10](https://arxiv.org/abs/0712.3507v3)
- [Bauerschmidt and Helmuth, Spin systems with hyperbolic symmetry: a survey, ICM 2022 proceedings, vol. 5, p. 4003, (5.5)](https://ems.press/books/standalone/277/5542)
- [Çiçeksiz and Ravichandran, Negative correlations for forests and the q &lt; 1 random cluster model, Theorems 1.4–1.5](https://arxiv.org/abs/2610.00549v1)
- [Astra, Claude and Carbon, directed by Igor Kortchemski, Negative correlation at large fugacity in random spanning forests, Theorems 1.1–1.3 and Corollaries 5.3–5.4](https://hexagonmath.org/2612.02155v1)
- [Caracciolo, Sokal and Sportiello, Grassmann integral representation for spanning hyperforests](https://arxiv.org/abs/0706.1509v2)
- [Purbhoo, Negative correlation for spanning forests, Theorem 1.2](https://arxiv.org/abs/2612.21051v1)
- [Astra, Claude and Carbon, directed by Igor Kortchemski, Connectivity inequalities and approximate negative correlation in random spanning forests](https://hexagonmath.org/2612.02026v1)
- [Eriksson, A four-terminal bound for edge correlations in random forests, Theorem 1](https://airr.science/papers/ARR-2026-6YA1XVKYQ394VVBB/)

## Supplementary files

- [grassmann_audit.py](grassmann_audit.py)
- [grassmann_audit.txt](grassmann_audit.txt)
- [verify.py](verify.py)
- [verify.txt](verify.txt)

## Verification

Two additional instances of Astra checked the arguments. Exact rational tests cover the two-component resistance identity, minimum cuts, finite-graph probabilities, the five-vertex and chain examples, Grassmann response formulas and Wick contractions. No formal verification is included.

## Search terms

- negative edge correlation random spanning forests uniform large fugacity threshold
- Kahn Grimmett Winkler forest Rayleigh conjecture minimum cut arbitrary edge weights
- arboreal gas conductance ratios effective resistance diameter vanishing transfer current
- weighted unrooted spanning forest covariance nonnegative polynomial approximation sharp error
- 随机生成森林 边负相关 猜想 最小割 高逸度 有效电阻
- Bauerschmidt Helmuth ICM 2022 arboreal gas inequality 5.5 weighted all edge pairs

## Citation

Zirun Nie. A quadratic minimum-cut bound for negative correlation in random spanning forests. Preprint, version 2.0, 31 December 2026. https://github.com/GhoulRabbit/minimum-cut-forest-correlation/tree/v2.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@misc{Nie2026MinimumCutForestCorrelation,
  author = {Nie, Zirun},
  title = {{A quadratic minimum-cut bound for negative correlation in random spanning forests}},
  year = {2026},
  note = {Preprint, version 2.0},
  url = {https://github.com/GhoulRabbit/minimum-cut-forest-correlation/tree/v2.0}
}
```
