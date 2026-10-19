\section{Constructive upper bounds via schedule composition}
\label{app:upper}

To establish the upper bounds in \eqref{eq:comparison} and Section~\ref{sec:short-sign},
we use the schedule composition theorems of Grimmer, Shu, and
Wang~\cite[Theorems~1 and~3]{gsw}. Each composed schedule is assigned a type
(type~S or type~F) and a positive parameter (its reciprocal rate in the
normalization of~\cite{gsw}). The empty schedule \([]\) has both types and
parameter \(1\). Given two type~S schedules \(a,b\) with parameters \(x,y\),
their \emph{S-join} forms the type~S schedule \([a,\mu_S,b]\) with parameter
\(J_S(x,y)\), and given a type~S schedule \(a\) of parameter \(x\) and a type~F
schedule \(b\) of parameter \(y\), their \emph{F-join} forms the type~F schedule
\([a,\mu_F,b]\) with parameter \(J_F(x,y)\), where
\[
  \begin{aligned}
    J_S(x,y)&=\frac{x+y+\sqrt{x^2+6xy+y^2}}{2},&\qquad
    \mu_S&=1+\frac{\sqrt{x^2+6xy+y^2}-x-y}{2},\\
    J_F(x,y)&=\frac{4x+y+\sqrt{y^2+8xy}}{2},&\qquad
    \mu_F&=1+\frac{\sqrt{y^2+8xy}-y}{4}.
  \end{aligned}
\]
Both \(J_S\) and \(J_F\) are strictly increasing in each argument and
positively homogeneous of degree \(1\). Every type~F schedule \(h\) of length
\(N\) constructed by this recursion satisfies the dimension-free upper bound
\[
  W_{N,d}(h)\le\frac1{2z}
  \qquad\text{for all }d\ge1,
\]
where \(z\) is its type~F parameter. A full binary tree with \(m\) empty leaves
and \(m-1\) internal join nodes therefore produces a positive schedule of
length \(N=m-1\).

\subsection{Explicit positive schedules for horizons three, four, and five}

Setting \(\rho=1+\sqrt2\) and \(x=J_S(\rho,1)=(\rho+1+\sqrt{\rho^2+6\rho+1})/2\),
the type~S schedules \((\sqrt2)\), \((\sqrt2,x-\rho)\), and
\((\sqrt2,2,\sqrt2)\) have parameters \(\rho\), \(x\), and
\(\rho^2=J_S(\rho,\rho)\), respectively. Joining a type~S schedule of parameter
\(u\) with the one-step type~F schedule \((3/2)\) (which has parameter
\(4=J_F(1,1)\)) inserts the step \(\mu_F=\sqrt{1+2u}\) and yields a type~F schedule of
parameter \(J_F(u,4)=2u+2+2\sqrt{1+2u}\). This produces the explicit positive
schedules of Grimmer--Shu--Wang~\cite[Sections~3.2.2--3.2.3]{gsw} for
\(N=3,4,5\):
\begin{center}
\begin{tabular}{@{}cll@{}}
\toprule
\(N\) & Positive schedule \(h\) & Upper bound on \(V^+_{N,d}\) (\(d\ge1\)) \\
\midrule
\(3\) & \((\sqrt2,\ 1+\sqrt2,\ 3/2)\) & \((3-2\sqrt2)/4<9/200\) \\
\(4\) & \(\bigl(\sqrt2,\ (\sqrt{10+8\sqrt2}-\sqrt2)/2,\ \sqrt{1+2x},\ 3/2\bigr)\) & \(<1/32\) \\
\(5\) & \(\bigl(\sqrt2,\ 2,\ \sqrt2,\ \sqrt{7+4\sqrt2},\ 3/2\bigr)\) & \(<5/206<1/41\) \\
\bottomrule
\end{tabular}
\end{center}
For \(N=4\), \(x>4\) gives \(J_F(x,4)>16\) and hence \(W_{4,d}(h)<1/32\). For
\(N=5\), \(\rho^2=3+2\sqrt2>29/5\) and \(\sqrt{1+2\rho^2}>7/2\) give
\(J_F(\rho^2,4)>103/5\) and hence \(W_{5,d}(h)<5/206<1/41\). The verifier in
\path{supplement/scalar-schedules/verify.py} checks these radical inequalities
by squaring positive expressions in exact rational arithmetic.

\subsection{Certified upper bounds for all horizons}

To certify the constants \(C_N\) in \eqref{eq:comparison}, we refine the
dyadic-seed and leaf-doubling argument of Grimmer, Shu, and
Wang~\cite[Section~4.2, Theorem~5, and Lemma~10]{gsw} (which gave the coefficient
\(0.42312/2=0.21156\) in our normalization for \(N\ge2^{18}-1\)).

Fix the denominator \(Q_0=2^{80}\). The certificate
\path{supplement/joint-horizon-dimension/certificates/upper-splits.json.gz}
records one selected S-tree and one selected F-tree for each leaf count
\(1\le m\le2^{22}-1=4{,}194{,}303\). Starting from numerator \(Q_0\) at \(m=1\),
each parent integer numerator \(c\) is obtained from its child numerators \(a,b\)
by replacing the square root in \(J_S\) or \(J_F\) with its integer square root
and rounding down, so \(2c-B\le0\) or \((2c-B)^2\le R\), where
\((B,R)=(a+b,a^2+6ab+b^2)\) for an S-join and \((B,R)=(4a+b,b^2+8ab)\) for an
F-join. By monotonicity of \(J_S\) and \(J_F\), the exact F-tree parameter at
leaf count \(m\) is at least \(A_m/Q_0\).

For the \(2^{21}=2{,}097{,}152\) dyadic seed leaf counts
\(2^{21}\le m\le2^{22}-1\), the verifier checks the integer inequality
\begin{equation}
  \frac{Q_0(m+1)^s}{2A_m}\le\frac{211556239176}{10^{12}},
  \qquad
  2097152\le m\le4194303.
  \label{eq:large-seeds}
\end{equation}
To enclose \((m+1)^s\) using only rational arithmetic, the module
\texttt{power\_enclosure.py} works at denominator \(2^{128}\), bounds
\(\log x=2\sum_{j=0}^{79}t^{2j+1}/(2j+1)+R\) (\(t=(x-1)/(x+1)\),
\(0\le R\le2t^{161}/[161(1-t^2)]\)) and \(\exp y\) through degree \(80\) with
outward geometric tails, evaluates upper bounds for \(x^s\) at \(16{,}385\)
equally spaced nodes on \([1,2]\), uses convexity of \(x^s\) (\(1<s<2\)) on each
subinterval to bound \(x^s\) by its secant chord, and multiplies outward by
\((1+\sqrt2)^{21}\). Replaying the full certificate checks \(8{,}388{,}604\)
joins and \(2{,}097{,}152\) seed comparisons~\eqref{eq:large-seeds}.

For any horizon \(N\ge2^{21}-1\), write \(n=N+1\ge2^{21}\) and choose the unique
integer \(j\ge0\) such that \(m=\lfloor n/2^j\rfloor\in[2^{21},2^{22}-1]\). In
the seed F-tree with \(m\) leaves, replace every empty S-leaf by \([\sqrt2]\)
(parameter \(\rho=1+\sqrt2\)) and every empty F-leaf by \([3/2]\) (parameter
\(4>\rho\)) \(j\) times successively. By monotonicity and degree-\(1\)
homogeneity of \(J_S\) and \(J_F\), each replacement doubles the leaf count and
multiplies the root F-parameter by at least \(\rho=2^s\), yielding a schedule of
length \(2^jm-1\le N\) with parameter at least \(\rho^jA_m/Q_0\). Appending
\(N-(2^jm-1)\) unit steps (which are descent steps on \(\mathcal F_d\)) and
using \(N+1=n<2^j(m+1)\) gives
\[
  V^+_{N,d}\le\frac{Q_0}{2A_m\rho^j}
  \le\frac{Q_0(m+1)^s}{2A_m}(N+1)^{-s}
  \le0.211556239176(N+1)^{-s}.
\]

Finally, the smaller certificate
\path{supplement/joint-horizon-dimension/certificates/small-upper-trees.json}
verifies \(V^+_{N,d}\le\frac3{10}(N+1)^{-s}\) for \(2\le N\le62\) and
\(Q_0(m+1)^s/(2A_m)\le219/1000\) for the dyadic seeds \(64\le m\le127\) (using
the rational upper bound \(s<159/125\), since \((1+\sqrt2)^{125}<2^{159}\)).
Both constants \(3/10\) and \(219/1000\) are strictly less than
\((1+\sqrt2)/8\approx0.301777\), and at \(N=1\) the single step \(h_1=3/2\)
achieves \(W_{1,d}(3/2)=1/8=((1+\sqrt2)/8)\cdot2^{-s}\), establishing
\eqref{eq:comparison} for all \(N\ge1\).
