\section{The three-step lower bound}
\label{sc-app:three}
Suppose $a,b,c\ge0$ and $w=W_{3,1}(a,b,c)\le1/28$, put $S=a+b+c$, and
$r=1/\sqrt{14}$. The witnesses give
\[
 S\ge13/2,\quad |(a-1)(b-1)(c-1)|\le r,\quad
 (a-1)_+\le r\sqrt{1+2b+2c},
\]
\[
 b\le1+r(a+1)\sqrt{1+2c},\qquad
 c\le1+\frac{r}{1+r}S.
\]
The first step inequality implies
$14a^2-26a+13\le2S$; it also holds for $a\le1$, since its left side
is at most $13$. Use $r<27/100$, $r/(1+r)<3/14$ and
$2uv\le u^2+v^2$ to obtain
\[
 b\le1+\frac{27}{200}\big((a+1)^2+1+2c\big)
 \le1+\frac{27}{200}\left(\frac{27a}7+\frac{15}{14}
                                      +\frac S7+2c\right).
\]
Adding $a+c$ and substituting $c\le1+3S/14$ gives
$1984S\le6761+4258a$. Combining this upper bound on $S$ with
$14a^2-26a+13\le2S$ yields
$13888a^2-30050a+6135\le0$. This polynomial is positive and
increasing for $a\ge39/20$, so
\[
 36/25<6135/4258\le a<39/20,\qquad S<38/5.
\]
The lower bound on $a$ gives $a-1>11/25$; the bound
$c\le1+3S/14$ gives $c<92/35$. Finally, $b=S-a-c$ and
$S\ge13/2$ give $b-1>129/140$.
If $c>1$, the quadratic product bound now gives
$c-1<(27/100)/[(11/25)(129/140)]=315/473<2/3$;
if $c\le1$, the conclusion $c<5/3$ already holds.
Returning to the middle step inequality and using
$\sqrt{13/3}<25/12$ gives $b<851/320$.
Thus $13/2\le S<39/20+851/320+5/3=1205/192<13/2$,
the required contradiction.

\section{The four-step covering certificate}
\label{sc-app:four}
Suppose $h_i\ge0$ and $w=W_{4,1}(h)\le1/41$.
Put $S=\sum h_i$, and let $P_i$ and $T_i$ be the sums of the steps
before and after $h_i$. Equations~\eqref{sc-eq:huber} and \eqref{sc-eq:leap} give
\begin{equation}
 S\ge39/4,\qquad
 (h_i-1)_+^2\le\frac2{41}(1+P_i)^2(1+2T_i).
 \label{sc-eq:four-necessary}
\end{equation}
The quadratics of curvatures $1$ and $4/5$ also give
\begin{equation}
 \prod_i|h_i-1|\le221/1000,\qquad
 \prod_i|h_i-5/4|\le603/1000.
 \label{sc-eq:four-products}
\end{equation}
These are valid outward relaxations, since
$(221/1000)^2>2/41$ and
$(603/1000)^2>5^9/(82\cdot4^8)$.

We first bound $S$. For the odd polynomial
$p(t)=t\prod_i(1-h_it^2)$, use the positive nodes
$z=(1,15/16,3/4,1/2,1/6)$. Define
\[
 A_j=\frac1{z_j}\prod_{k\ne j}\frac{-z_k^2}{z_j^2-z_k^2},
 \qquad \sigma_j=\sum_{k\ne j}z_k^{-2},\qquad t=\min_j\sigma_j.
\]
Comparing the linear and cubic coefficients in odd Lagrange interpolation gives
$1=\sum A_jp(z_j)$ and $S=\sum \sigma_jA_jp(z_j)$.
Equation~\eqref{sc-eq:quadratic} with $\lambda=s^2$, $s\in[-1,1]$, gives
$\norm{p}_{[-1,1]}\le\sqrt{2/41}<221/1000$. Subtracting $t$ times
the first interpolation identity from the second, we obtain
\[
 S\le t+\frac{221}{1000}\sum_j(\sigma_j-t)|A_j|
 =\frac{1781}{225}+\frac{221}{1000}\frac{26660981}{543375}
 =\frac{10193191801}{543375000}<19.
\]
Combining this with \eqref{sc-eq:four-necessary} gives the initial box
\[
 0\le h_1\le5/2,\quad0\le h_2\le6,\quad
 0\le h_3\le8,\quad0\le h_4\le9/2.
\]
Use $T_1<19$ for the first bound, $P_4<19-h_4$ for the last,
then $P_2<5/2,T_2<19$ for the second, and
$P_3<5/2+6,T_3<9/2$ for the third. In each case, substituting these
bounds into \eqref{sc-eq:four-necessary} and squaring positive quantities
gives the stated rational bound.

The certificate
\path{supplement/scalar-schedules/certificates/four-step-cover.json}
excludes this box by three interval
rules. The sum bounds $39/4\le S<19$ bound each coordinate from
below using the other coordinates' upper endpoints, and from above
using their lower endpoints. Upper bounds $\bar P_i,\bar T_i$
in \eqref{sc-eq:four-necessary} give
$h_i\le1+(221/1000)(1+\bar P_i)\sqrt{1+2\bar T_i}$.
For either product in \eqref{sc-eq:four-products}, let $m_i$ be the
minimum distance from coordinate interval $i$ to the corresponding
root, $1$ or $5/4$.
A product $\prod m_i$ above the threshold rejects the box;
otherwise, if $\prod_{j\ne i}m_j>0$, the distance of $h_i$ from
that root is at most the threshold divided by that product.

Endpoints are integer multiples of $10^{-6}$, rounded outward, so the
resulting intervals contain every real schedule in the original box.
Integer square roots and exact squared comparisons
enclose each root. An unresolved box is bisected into two closed
children whose union covers it. The retained complete binary tree
has ten splits and eleven rejected leaves: 21 boxes, maximum depth five.
Each rejection follows from the necessary inequalities above.
The verifier reconstructs the entire tree, checks completeness, and
compares it with the supplied certificate. This proves the four-step assertion in Proposition~\ref{sc-prop:short}.
