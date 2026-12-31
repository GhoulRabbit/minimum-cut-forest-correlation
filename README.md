# A near-quadratic minimum-cut bound for negative correlation in random spanning forests

Zirun Nie · Qiuzhen College, Tsinghua University · Version 1.0, 31 December 2026

[Paper](https://ghoulrabbit.github.io/minimum-cut-forest-correlation/paper.pdf) · [Repository PDF](paper.pdf) · [Source](paper.tex) · [Paper page](https://ghoulrabbit.github.io/minimum-cut-forest-correlation/) · [Version 1.0](https://github.com/GhoulRabbit/minimum-cut-forest-correlation/tree/v1.0)

[grassmann_audit.py](grassmann_audit.py) · [grassmann_audit.txt](grassmann_audit.txt) · [verify.py](verify.py) · [verify.txt](verify.txt)

In a finite graph, choose an acyclic edge set with probability proportional to the product of its edge weights. Does conditioning on one edge being present decrease the probability of another edge?

Theorem 1.1 proves nonpositive correlation whenever every nontrivial cut of an $n$-vertex graph has weight at least $C n^2\log(2n)$ for an absolute constant $C$. Strict negative correlation holds precisely when the two distinct edges lie on a common cycle of the positive support. A single sufficiently heavy spanning tree suffices, with arbitrary nonnegative weights on all other edges.

## Origin of the question

The weighted question appears in [Grimmett and Winkler, equation (1.7)](https://arxiv.org/abs/math/0302185v3) and [Kahn and Neiman, Conjecture 10](https://arxiv.org/abs/0712.3507v3). [Bauerschmidt and Helmuth](https://ems.press/books/standalone/277/5542) discuss it in their ICM 2022 survey, volume 5, p. 4003, equation (5.5).

[Çiçeksiz and Ravichandran](https://arxiv.org/abs/2610.00549v1) study the first two terms of the Rayleigh difference and give examples with arbitrarily many vanishing coefficients. [Astra, Claude and Carbon, directed by Igor Kortchemski](https://hexagonmath.org/2612.02155v1), prove the inequality at weights $\lambda c$ for each fixed positive vector $c$ and all sufficiently large $\lambda$. Corollary 5.4 there gives an explicit threshold involving the reciprocal of the first nonzero coefficient of the Rayleigh difference. This threshold can diverge near cancellation even if the minimum cut remains bounded below.

Our threshold is uniform in all ratios of the weights. It suffices that $\lambda\,\kappa(c)\ge Cn^2\log(2n)$, where $\kappa(c)$ is the total conductance of a minimum cut. The vector $c$ may change with $\lambda$. The conjecture for arbitrary activities remains open.

## Uniform approximation and lower bounds

Theorem 1.2 approximates the negative covariance divided by $c_e c_f$ for weights $w=c/t$. Both a nonnegative resolvent and its truncation through degree $n-2$ achieve the following relative errors.

| Normalization | Range | Relative error |
| --- | --- | --- |
| Effective resistance diameter of $c$ at most one | $0<t\le c_0/n^2$ | $O(n\sqrt t)$ |
| Minimum cut of $c$ at least $n-1$ | $0<t\le c_0/(n\log(2n))$ | $O(\sqrt{nt\log(2n)})$ |

The estimates include vanishing transfer currents and changes of support. Proposition 9.1 gives a five-vertex example with relative error $\sqrt t/5+O(t)$. Theorem 1.3 and Section 10 show that the first row is sharp jointly in both parameters. Two subdivisions of a chain have almost identical approximations, while the relative changes in the exact answer accumulate across the layers. In terms of the actual minimum-cut weight $\kappa=\kappa(w)$ the second row gives an upper bound of order $n\sqrt{\log(2n)/\kappa}$, while the chains attain at least order $n/\sqrt\kappa$. Both families satisfy strict negative correlation.

## Reproduction

Compile `paper.tex` with XeLaTeX, Times New Roman and XITS Math. Run XeLaTeX until the references stabilize.

Run `python verify.py` with Python 3.10 or later. The script uses the standard library and rational arithmetic. It checks the two-component forest identity and cut inequality on 17 weighted graphs with 119 choices of root, compares the exact forest law and both approximations in 33 base cases, verifies the five-vertex asymptotics and tests the layer transfer formula by independent enumeration. It also checks 512 weighted cycles with chords. Run the standalone script `python grassmann_audit.py` to check the response equation, contraction charges, Gaussian Wick identities and their interaction with integration by parts on finite exterior algebras. The [algebra verification output](grassmann_audit.txt) records the counts. The finite tests supplement the mathematical proofs in the paper.

## 随机生成森林边负相关的近二次最小割界

在 n 个顶点的加权无根生成森林中，如果每个非平凡割的总权重至少为 C n² log(2n)，则任意两条不同边的协方差非正。严格负相关恰好发生在两边同属正权支撑图的一个圈时。Bauerschmidt 和 Helmuth 在 2022 年国际数学家大会论文集第 4003 页式 (5.5) 列出了这条问题。前人的一般图大逸度定理先固定权比，本稿允许权比任意改变。对实际边权的有效电阻直径 t ≤ c/n²，非负系数多项式近似的相对误差为 O(n√t)，两族分层图达到同阶。按实际最小割权重 κ 衡量，在上述范围内上界为 O(n√(log(2n)/κ))，例子的下界为 n/√κ 量级。一般权重下的原猜想仍待解决。

## Citation

Zirun Nie. A near-quadratic minimum-cut bound for negative correlation in random spanning forests. Preprint, version 1.0, 31 December 2026. https://github.com/GhoulRabbit/minimum-cut-forest-correlation/tree/v1.0

[Citation file](CITATION.cff) · [File checksums](SHA256SUMS)

```bibtex
@unpublished{Nie2026MinimumCutForest,
  author = {Nie, Zirun},
  title = {{A near-quadratic minimum-cut bound for negative correlation in random spanning forests}},
  year = {2026},
  note = {Preprint, version 1.0, 31 December 2026},
  url = {https://github.com/GhoulRabbit/minimum-cut-forest-correlation/tree/v1.0}
}
```
