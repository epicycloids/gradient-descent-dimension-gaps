\section{Deleting negative steps in one dimension}
\begin{lemma}[A terminal-point inclusion]
Let $f:\R\to\R$ have continuous derivative, a minimizer $x_*$, and
$(x-x_*)f'(x)\ge0$ for all $x$. Replace one negative step of any finite
schedule by zero. Every terminal point attainable by the modified
schedule from $[x_*-R,x_*+R]$ is attainable by the original schedule
from the same interval, using the same function.
\label{sc-lem:delete}
\end{lemma}
\begin{proof}
Write $T_b(x)=x-bf'(x)$. If the negative step is $-a$, $a>0$, write
the original terminal map as $S\circ T_{-a}\circ P$, where $P$ and $S$
are the compositions of the steps before and after $-a$.
Fix an initial point $x_0$, and set $z=P(x_0)$
and $Q=T_{-a}\circ P$. The map $Q$ is continuous and fixes $x_*$.
Moreover, $Q(x_0)=z+af'(z)$ lies at or beyond $z$ on the ray from
$x_*$ through $z$. Hence $z$ lies between $Q(x_*)$ and $Q(x_0)$.
The intermediate value theorem gives a point $u$ on the segment
from $x_*$ to $x_0$ with $Q(u)=z$. This point satisfies
$|u-x_*|\le|x_0-x_*|$, and the original schedule ends at
$S(Q(u))=S(P(x_0))$.
\end{proof}
\begin{theorem}[Scalar sign equivalence]
For every real schedule $h$, $W_{N,1}(h)\ge W_{N,1}(h_+)$.
Consequently $V^\R_{N,1}=V^+_{N,1}$ at every horizon.
\label{sc-thm:scalar-sign}
\end{theorem}
\begin{proof}
Apply Lemma~\ref{sc-lem:delete} successively to the negative entries and
take the supremum over objectives and initial points. Then
$W_{N,1}(h)\ge W_{N,1}(h_+)\ge V^+_{N,1}$. Taking infima gives one
inequality between the minimax values. The inclusion
$[0,\infty)^N\subset\R^N$ gives the reverse inequality.
\end{proof}
The proof also applies coordinatewise to objectives separable in an
orthonormal coordinate system. The replacement initial point lies no
farther from the chosen minimizer in each coordinate, and hence in
Euclidean distance. This includes all convex quadratics.

\section{Sign equivalence through five steps}
\label{sec:short-sign}
We combine scalar sign deletion with lower bounds for nonnegative
schedules of at most four steps and positive upper bounds at the
next horizon.

\subsection{Three elementary lower bounds}
For a nonnegative schedule with step sum $S$, take the Huber function
\[
 f_\delta(x)=
 \begin{cases}
 x^2/2,& |x|\le\delta,\\
 \delta|x|-\delta^2/2,& |x|\ge\delta,
 \end{cases}
 \qquad \delta=1/(1+2S).
\]
Starting at $1$, every iterate lies on the positive affine branch:
$x_i=1-\delta\sum_{j=1}^i h_j\ge\delta$. Hence
\begin{equation}
 W_{N,1}(h)\ge\frac1{2(1+2S)}.
 \label{sc-eq:huber}
\end{equation}
The quadratic of curvature $\lambda\in[0,1]$ gives
\begin{equation}
 W_{N,1}(h)\ge\frac{\lambda}{2}\prod_i(1-\lambda h_i)^2.
 \label{sc-eq:quadratic}
\end{equation}
The following bound, which depends on the order of the steps, is due to
Tsai--Fatkhullin--Zhang--He~\cite[Lemma~3.1]{tfzh}. Their lemma is
stated for positive steps; the scalar construction below also permits
zero steps. The bound is trivial when the selected step is at most one.
If $b$ is one selected step, $P$ is the sum of the steps preceding it,
and $T$ is the sum of the steps following it, then
\begin{equation}
 W_{N,1}(h)\ge
 \frac{(b-1)_+^2}{2(1+P)^2(1+2T)}.
 \label{sc-eq:leap}
\end{equation}
For $b>1$, take $f'(x)=\min\{\delta,\max\{-\epsilon,x\}\}$,
the asymmetric Huber derivative with constant values
$-\epsilon$ and $\delta$, where
$\delta=(1+P)^{-1}$ and $\epsilon=\delta(b-1)/(1+2T)$.
From $1$, the prefix reaches $\delta$ in the positive affine region.
The selected step reaches $-\delta(b-1)$; all subsequent queries stay
in the negative affine region. The endpoint is
$-\delta(b-1)+\epsilon T\le-\epsilon$, giving \eqref{sc-eq:leap}.

\begin{proposition}[Lower bounds for short nonnegative schedules]
Every nonnegative scalar schedule of two, three, or four steps has
worst case strictly greater than, respectively,
\[
 \frac9{200},\qquad \frac1{28},\qquad \frac1{41}.
 \label{sc-eq:short-lowers}
\]
Zero steps are allowed.
\label{sc-prop:short}
\end{proposition}
\begin{proof}[Proof for two steps]
Suppose $w=W_{2,1}(a,b)\le9/200$ for $a,b\ge0$, and put
$S=a+b$ and $T=ab$.
Equation~\eqref{sc-eq:huber} gives $S\ge91/18$, and
\eqref{sc-eq:quadratic} at $\lambda=1$ gives $T\le S-7/10$.
At $\lambda=1/2$, therefore,
$1-S/2+T/4\le33/40-S/4\le-79/180$.
This forces $w\ge6241/129600>9/200$, a contradiction.
The three- and four-step proofs are in
Appendices~\ref{sc-app:three} and \ref{sc-app:four}.
\end{proof}

The scalar lower bounds and the positive upper bounds of
Grimmer--Shu--Wang~\cite[Sections~3.2.2--3.2.3]{gsw} give the following comparisons
in every dimension.
Section~\ref{app:upper} specifies the schedules and derives the upper bounds.
\begin{center}
\begin{tabular}{@{}cll@{}}
\toprule
$N$ & Lower bound with a negative step & Positive upper bound\\
\midrule
3 & $>9/200$ & $(3-2\sqrt2)/4<9/200$\\
4 & $>1/28$ & $<1/32$\\
5 & $>1/41$ & $<5/206<1/41$\\
\bottomrule
\end{tabular}
\end{center}

\begin{theorem}[Short-horizon sign equivalence]
\label{sc-thm:short-sign}
For $d\ge1$ and $N\le5$, $V^\R_{N,d}=V^+_{N,d}$.
For $N=3,4,5$, schedules containing a negative step are separated
strictly from a feasible positive upper bound.
\end{theorem}
\begin{proof}
A schedule of length $N$ containing a negative entry has at most $N-1$
positive entries. Scalar embedding and Theorem~\ref{sc-thm:scalar-sign}
bound its worst case below by that of the scalar schedule $h_+$.
Delete zeros and pad to $N-1$ entries with zeros. For $N=3,4,5$,
Proposition~\ref{sc-prop:short} and the positive comparisons prove the claim.
For $N\le2$, every negative entry is at a boundary. A final negative
step cannot lower the objective, by convexity. For a leading negative
step $-a$, initialize instead at $\operatorname{prox}_{af}(x_0)$;
its distance to a minimizer is no greater and the negative step then
lands exactly at $x_0$. This reproduces the zero-step trajectory.
Successive deletion proves equality for these horizons too.
\end{proof}
A strict advantage from negative steps would require $d\ge2$ and
$N\ge6$. It would also require at least five strictly positive entries:
with at most four, retaining the positive entries and padding with zeros gives a
four-step scalar schedule with worst case greater than $1/41$, whereas
the five-step schedule in Section~\ref{app:upper}, padded with zeros,
has worst case less than $1/41$.
