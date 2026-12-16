# The Optimal Stepsize Rate of Gradient Descent Depends on the Dimension

[Read the paper (PDF)](optimal-stepsize-rate.pdf)

Choose the $N$ stepsizes of gradient descent before seeing the function. Let $V(N,d)$ be the best possible worst-case value of $f(x_N)-f(x^\star)$ over the convex functions on $\mathbb{R}^d$ whose gradient has Lipschitz constant one, starting at distance at most one from a minimizer $x^\star$.

The silver stepsize schedule of [Altschuler and Parrilo](https://arxiv.org/abs/2309.16530) gives $V(N,d)=O(N^{-s})$ with $s=\log_2(1+\sqrt2)\approx1.2716$, in every dimension. [Jeong and Hong](https://arxiv.org/abs/2611.30100) proved that this rate is optimal when the dimension is not restricted. The paper shows that the dimension matters.

**Theorem.** There are absolute constants $c_1,C_1,c_2,C_2,c_3,C_3>0$ such that for all $N\geq1$ and $d\geq1$,

```math
\frac{c_3}{(1+\log(N+1))^{C_3}}\,(N+1)^{-(s+C_1e^{-c_1d})}\;\leq\;V(N,d)\;\leq\;2\,(N+1)^{-(s+c_2e^{-C_2d})}.
```

- In any fixed dimension, some schedule beats the silver rate by a power of $N$.
- The possible improvement in the exponent decreases exponentially with the dimension.
- If the dimension grows with $N$, however slowly, the best exponent is exactly $s$.
- Up to a power of $\log N$, the rate $N^{-s}$ is the best possible once $d$ is at least a certain multiple of $\log\log N$, and it is not when $d$ is less than a smaller multiple.

All of this holds for nonnegative stepsizes and for stepsizes of either sign, and also when the final gradient is measured instead of the objective gap. The improvement is of theoretical interest only: for $d=1$, the proven gain in the exponent is about $10^{-2.8\times10^{10}}$.

## AI disclosure

This paper was produced largely by AI models, working on questions posed by the author and under the author's direction. The proofs build on the work of others, in particular the silver schedule of Altschuler and Parrilo, the rules for joining schedules of Zhang and Jiang and of Grimmer, Shu, and Wang, and the lower bounds of Ye and Liu and of Jeong and Hong; see Section 1.4 of the paper. The theorems, and most of what is new in their proofs, are due to GPT-6.3 Astra. The text, and the present form of several of the proofs, are due to Claude Fable 5.2. Both models were also used to check the proofs and the references. The paper credits the sources that we know of, but the models may have used ideas from other work without identifying it. The author is responsible for the content of the paper.

The paper has not been peer reviewed. Corrections are welcome as issues.

## Building the paper

The LaTeX source is in `paper/`. Run `tectonic main.tex` there, or `latexmk -pdf main.tex`.

## Citation

```bibtex
@misc{Bell2026,
  author       = {Logan Bell},
  title        = {The Optimal Stepsize Rate of Gradient Descent Depends on the Dimension},
  year         = {2026},
  howpublished = {\url{https://github.com/epicycloids/gradient-descent-dimension-gaps}}
}
```

The paper is licensed under [CC BY 4.0](LICENSE).
