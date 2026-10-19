\section{Deleting negative steps in one dimension}
\label{sec:scalar-sign}

\begin{lemma}[One-dimensional terminal-point inclusion]
\label{sc-lem:delete}
Let \(f:\R\to\R\) be continuously differentiable with a minimizer \(x_*\) and
\((x-x_*)f'(x)\ge0\) for all \(x\in\R\). If one negative step of any finite
schedule is replaced by zero, then every terminal point attainable by the
modified schedule from \([x_*-R,x_*+R]\) is also attainable by the original
schedule from \([x_*-R,x_*+R]\) on the same function \(f\).
\end{lemma}

\begin{proof}
Write \(T_b(x)=x-bf'(x)\). If the negative step is \(-a\) with \(a>0\), factor
the terminal map of the original schedule as \(S\circ T_{-a}\circ P\), where
\(P\) and \(S\) are the compositions of the step maps preceding and following
\(-a\). For any initial point \(x_0\in[x_*-R,x_*+R]\), set \(z=P(x_0)\) and
\(Q=T_{-a}\circ P\). The map \(Q\) is continuous and fixes \(x_*\). Because
\((z-x_*)f'(z)\ge0\) and \(a>0\), the point \(Q(x_0)=z+af'(z)\) lies on the ray
from \(x_*\) through \(z\) at distance \(|Q(x_0)-x_*|\ge|z-x_*|\), so \(z\) lies
on the closed segment between \(Q(x_*)=x_*\) and \(Q(x_0)\). By the intermediate
value theorem, there exists a point \(u\) on the closed segment between \(x_*\)
and \(x_0\) such that \(Q(u)=z\). Then \(|u-x_*|\le|x_0-x_*|\le R\), and the
original schedule starting from \(u\) terminates at
\(S(Q(u))=S(z)=S(P(x_0))\).
\end{proof}

\begin{theorem}[Scalar sign equivalence at every horizon]
\label{sc-thm:scalar-sign}
For every horizon \(N\ge1\) and every schedule \(h\in\R^N\),
\(W_{N,1}(h)\ge W_{N,1}(h_+)\), where \((h_+)_i=\max(h_i,0)\). Consequently,
\(V^\R_{N,1}=V^+_{N,1}\) for all \(N\ge1\).
\end{theorem}

\begin{proof}
Applying Lemma~\ref{sc-lem:delete} successively to each negative entry of \(h\)
and taking the supremum over \((f,x_0)\) gives
\(W_{N,1}(h)\ge W_{N,1}(h_+)\ge V^+_{N,1}\). Taking the infimum over
\(h\in\R^N\) gives \(V^\R_{N,1}\ge V^+_{N,1}\), while the inclusion
\([0,\infty)^N\subset\R^N\) gives \(V^\R_{N,1}\le V^+_{N,1}\).
\end{proof}

The same argument applies coordinatewise to any objective \(f\in\mathcal F_d\)
that is separable in an orthonormal basis of \(\R^d\) (in particular, to all
convex quadratics): replacing \(x_0\) by \(u\) coordinatewise does not increase
any coordinate distance \(|u_j-x_{*,j}|\le|x_{0,j}-x_{*,j}|\), and therefore
preserves the Euclidean radius bound \(\norm{u-x_*}\le\norm{x_0-x_*}\le1\).

\section{Sign equivalence in every dimension through five steps}
\label{sec:short-sign}

We now combine Theorem~\ref{sc-thm:scalar-sign} with sharp lower bounds for
nonnegative scalar schedules of length \(N\le4\) and the composed positive
schedules of Section~\ref{app:upper} to establish \(V^\R_{N,d}=V^+_{N,d}\) in all
dimensions \(d\ge1\) for \(N\le5\).

\subsection{Three scalar test families and short-horizon lower bounds}

For any nonnegative schedule \(h=(h_1,\ldots,h_N)\in[0,\infty)^N\) with total
step sum \(S=\sum_{i=1}^N h_i\), three elementary scalar test families bound
\(W_{N,1}(h)\) from below:
\begin{enumerate}
\item \emph{Symmetric affine-trajectory Huber test.} Taking
  \(f_\delta(x)=x^2/2\) for \(|x|\le\delta\) and \(\delta|x|-\delta^2/2\) for
  \(|x|\ge\delta\) with \(\delta=(1+2S)^{-1}\) and \(x_0=1\) keeps every iterate
  \(x_i=1-\delta\sum_{j\le i}h_j\ge\delta\) on the positive affine branch, giving
  \begin{equation}
    W_{N,1}(h)\ge\frac1{2(1+2S)}.
    \label{sc-eq:huber}
  \end{equation}
\item \emph{Scalar quadratic test.} Taking \(f_\lambda(x)=\frac12\lambda x^2\)
  with \(\lambda\in[0,1]\) and \(x_0=1\) gives
  \begin{equation}
    W_{N,1}(h)\ge\frac\lambda2\prod_{i=1}^N(1-\lambda h_i)^2.
    \label{sc-eq:quadratic}
  \end{equation}
\item \emph{Asymmetric wait-and-leap Huber test.} Following
  Tsai--Fatkhullin--Zhang--He~\cite[Lemma~3.1]{tfzh} (extended to include zero
  steps), select any step \(b=h_k\), and let \(P=\sum_{i<k}h_i\) and
  \(T=\sum_{i>k}h_i\) denote its prefix and suffix sums. Then
  \begin{equation}
    W_{N,1}(h)\ge\frac{(b-1)_+^2}{2(1+P)^2(1+2T)}.
    \label{sc-eq:leap}
  \end{equation}
  Indeed, for \(b>1\), the convex \(1\)-smooth function \(f\) with \(f(0)=0\)
  and derivative \(f'(x)=\min\{\delta,\max\{-\epsilon,x\}\}\), where
  \(\delta=(1+P)^{-1}\) and \(\epsilon=\delta(b-1)/(1+2T)\), starts at \(x_0=1\)
  and reaches \(\delta\) after the prefix \(P\), jumps to \(-\delta(b-1)\) at the
  step \(b\), and remains in the negative affine region \((-\infty,-\epsilon]\)
  throughout the suffix \(T\), ending at \(-\delta(b-1)+\epsilon T\le-\epsilon\)
  with value \(\frac12\epsilon^2(1+2T)\).
\end{enumerate}

\begin{proposition}[Scalar lower bounds for two, three, and four nonnegative steps]
\label{sc-prop:short}
Every nonnegative schedule \(h\in[0,\infty)^N\) of length \(N=2,3,4\) satisfies,
respectively,
\begin{equation}
  W_{2,1}(h)>\frac9{200},
  \qquad
  W_{3,1}(h)>\frac1{28},
  \qquad
  W_{4,1}(h)>\frac1{41}.
  \label{sc-eq:short-lowers}
\end{equation}
\end{proposition}

\begin{proof}[Proof for \(N=2\)]
Suppose \(h=(a,b)\in[0,\infty)^2\) has \(w=W_{2,1}(a,b)\le9/200\), and write
\(S=a+b\) and \(T=ab\). Inequality \eqref{sc-eq:huber} gives \(S\ge91/18\), and
\eqref{sc-eq:quadratic} at \(\lambda=1\) gives \(|1-S+T|\le\sqrt{2w}\le3/10\), so
\(T\le S-7/10\). Evaluating \eqref{sc-eq:quadratic} at \(\lambda=1/2\) then gives
\[
  1-\frac S2+\frac T4\le\frac{33}{40}-\frac S4\le-\frac{79}{180},
\]
so \(w\ge\frac14(79/180)^2=6241/129600>9/200\), a contradiction. The proofs for
\(N=3\) and \(N=4\) are given in Appendices~\ref{sc-app:three}
and~\ref{sc-app:four}.
\end{proof}

\subsection{Proof of sign equivalence through horizon five}

Combining Proposition~\ref{sc-prop:short} with the dimension-free upper bounds
for \(N=3,4,5\) from Section~\ref{app:upper} yields a strict separation at each
horizon between any schedule containing at least one negative step and an
explicit positive schedule:
\begin{center}
\begin{tabular}{@{}cll@{}}
\toprule
Horizon \(N\) & Any schedule in \(\R^N\) with a negative step & Explicit positive schedule in \((0,\infty)^N\) \\
\midrule
\(3\) & \(W_{3,d}(h)\ge W_{2,1}>9/200\) & \(V^+_{3,d}\le(3-2\sqrt2)/4<9/200\) \\
\(4\) & \(W_{4,d}(h)\ge W_{3,1}>1/28\) & \(V^+_{4,d}<1/32<1/28\) \\
\(5\) & \(W_{5,d}(h)\ge W_{4,1}>1/41\) & \(V^+_{5,d}<5/206<1/41\) \\
\bottomrule
\end{tabular}
\end{center}

\begin{theorem}[Sign equivalence through five steps]
\label{sc-thm:short-sign}
For every dimension \(d\ge1\) and every horizon \(1\le N\le5\),
\[
  V^\R_{N,d}=V^+_{N,d}.
\]
Moreover, for \(N\in\{3,4,5\}\), every schedule \(h\in\R^N\) with at least one
negative entry satisfies \(W_{N,d}(h)>V^+_{N,d}\).
\end{theorem}

\begin{proof}
If \(h\in\R^N\) contains at least one negative entry, then \(h_+\in[0,\infty)^N\)
has at most \(N-1\) positive entries, so deleting its zero entries (and padding
to length \(N-1\) with zeros) gives a nonnegative schedule \(\tilde h\in[0,\infty)^{N-1}\)
with \(W_{N,1}(h_+)=W_{N-1,1}(\tilde h)\). By dimension monotonicity and
Theorem~\ref{sc-thm:scalar-sign},
\[
  W_{N,d}(h)\ge W_{N,1}(h)\ge W_{N,1}(h_+)=W_{N-1,1}(\tilde h).
\]
For \(N\in\{3,4,5\}\), Proposition~\ref{sc-prop:short} and the table above give
\(W_{N-1,1}(\tilde h)>V^+_{N,d}\), proving both assertions for \(N=3,4,5\).

For \(N\le2\), any negative step occurs at the beginning or end of the schedule.
A final negative step cannot decrease \(f(x_N)\) because
\(\ip{\nabla f(x_{N-1})}{x_N-x_{N-1}}>0\) whenever \(\nabla f(x_{N-1})\ne0\).
For an initial negative step \(-a\) (\(a>0\)), replacing any initial point
\(x_0\) (\(\norm{x_0-x_*}\le1\)) by its proximal point
\(u=\operatorname{prox}_{af}(x_0)=(I+a\nabla f)^{-1}(x_0)\) satisfies
\(\norm{u-x_*}\le\norm{x_0-x_*}\le1\) by nonexpansiveness of the proximal
operator and \(u+a\nabla f(u)=x_0\), so the first step from \(u\) lands at
\(x_0\) and reproduces the remaining trajectory. Thus \(V^\R_{N,d}=V^+_{N,d}\)
for \(N=1,2\) as well.
\end{proof}

By the same argument, any schedule \(h\in\R^N\) (\(N\ge6\)) that achieves
\(W_{N,d}(h)<V^+_{N,d}\) must have \(d\ge2\) and at least five strictly positive
entries (since otherwise \(h_+\) reduces to a four-step nonnegative schedule with
\(W_{N,d}(h)\ge W_{4,1}(\tilde h)>1/41>V^+_{5,d}\ge V^+_{N,d}\)).
