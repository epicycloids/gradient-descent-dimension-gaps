\section{The three-step scalar lower bound}
\label{sc-app:three}

Suppose for contradiction that \(h=(a,b,c)\in[0,\infty)^3\) satisfies
\(w=W_{3,1}(a,b,c)\le1/28\), and write \(S=a+b+c\) and \(r=1/\sqrt{14}\). The
three scalar test families \eqref{sc-eq:huber}--\eqref{sc-eq:leap} give
\[
  S\ge\frac{13}{2},
  \qquad
  \bigl|(a-1)(b-1)(c-1)\bigr|\le r,
  \qquad
  (a-1)_+\le r\sqrt{1+2b+2c},
\]
\[
  b\le1+r(a+1)\sqrt{1+2c},
  \qquad
  c\le1+\frac{r}{1+r}S.
\]
Squaring the bound on \((a-1)_+\) gives \(14a^2-26a+13\le2S\) (which also holds
for \(a\le1\) since \(14a^2-26a+13\le13\le2S\)). Using \(r<27/100\),
\(r/(1+r)<3/14\), and \(2(a+1)\sqrt{1+2c}\le(a+1)^2+1+2c\) gives
\[
  b\le1+\frac{27}{200}\bigl((a+1)^2+1+2c\bigr)
   \le1+\frac{27}{200}\left(\frac{27a}{7}+\frac{15}{14}+\frac S7+2c\right).
\]
Adding \(a+c\) to both sides and substituting \(c\le1+3S/14\) yields
\(1984S\le6761+4258a\). Combining this upper bound on \(S\) with
\(14a^2-26a+13\le2S\) gives the quadratic inequality
\[
  13888a^2-30050a+6135\le0.
\]
Because \(13888a^2-30050a+6135\) is positive and increasing for \(a\ge39/20\),
and \(S\ge13/2\) in \(1984S\le6761+4258a\) forces \(a\ge6135/4258>36/25\), we
obtain
\[
  \frac{36}{25}<a<\frac{39}{20},
  \qquad
  S<\frac{38}{5}.
\]
Consequently, \(a-1>11/25\), \(c\le1+3S/14<92/35\), and
\(b-1=S-a-c-1>129/140\). If \(c>1\), the product bound
\(|(a-1)(b-1)(c-1)|\le r<27/100\) gives
\[
  c-1<\frac{27/100}{(11/25)(129/140)}=\frac{315}{473}<\frac23,
\]
so in all cases \(c<5/3\). Substituting \(a<39/20\) and \(c<5/3\) into
\(b\le1+r(a+1)\sqrt{1+2c}\) and using \(r<27/100\) and \(\sqrt{13/3}<25/12\)
gives \(b<851/320\). Summing the three upper bounds yields
\[
  \frac{13}{2}\le S=a+b+c<\frac{39}{20}+\frac{851}{320}+\frac53=\frac{1205}{192}<\frac{13}{2},
\]
a contradiction. This proves \(W_{3,1}(h)>1/28\) in Proposition~\ref{sc-prop:short}.

\section{The four-step scalar covering certificate}
\label{sc-app:four}

Suppose \(h=(h_1,h_2,h_3,h_4)\in[0,\infty)^4\) satisfies
\(w=W_{4,1}(h)\le1/41\). Write \(S=\sum_{i=1}^4 h_i\), and let
\(P_i=\sum_{j<i}h_j\) and \(T_i=\sum_{j>i}h_j\). Inequalities
\eqref{sc-eq:huber} and \eqref{sc-eq:leap} give
\begin{equation}
  S\ge\frac{39}{4},
  \qquad
  (h_i-1)_+^2\le\frac2{41}(1+P_i)^2(1+2T_i)
  \quad(1\le i\le4),
  \label{sc-eq:four-necessary}
\end{equation}
and the quadratic test \eqref{sc-eq:quadratic} at curvatures \(\lambda=1\) and
\(\lambda=4/5\) (using \((221/1000)^2>2/41\) and
\((603/1000)^2>5^9/(82\cdot4^8)\)) gives the outward rational relaxations
\begin{equation}
  \prod_{i=1}^4|h_i-1|\le\frac{221}{1000},
  \qquad
  \prod_{i=1}^4\left|h_i-\frac54\right|\le\frac{603}{1000}.
  \label{sc-eq:four-products}
\end{equation}

To bound \(S\) from above, apply odd Lagrange interpolation to the residual
polynomial \(p(t)=t\prod_{i=1}^4(1-h_it^2)\) at the five positive nodes
\(z=(1,15/16,3/4,1/2,1/6)\). With
\[
  A_j=\frac1{z_j}\prod_{k\ne j}\frac{-z_k^2}{z_j^2-z_k^2},
  \qquad
  \sigma_j=\sum_{k\ne j}z_k^{-2},
  \qquad
  t=\min_{1\le j\le5}\sigma_j=\frac{1781}{225},
\]
matching the coefficients of \(t\) and \(t^3\) in \(p(t)\) gives
\(1=\sum_{j=1}^5 A_jp(z_j)\) and \(S=\sum_{j=1}^5\sigma_jA_jp(z_j)\). Since
\(\max_{[-1,1]}|p|\le\sqrt{2/41}<221/1000\) by \eqref{sc-eq:quadratic}, we obtain
\[
  S\le t+\frac{221}{1000}\sum_{j=1}^5(\sigma_j-t)|A_j|
   =\frac{1781}{225}+\frac{221}{1000}\cdot\frac{26660981}{543375}
   =\frac{10193191801}{543375000}<19.
\]
Substituting \(S<19\) into \eqref{sc-eq:four-necessary} successively bounds
\(h_1\le5/2\) (using \(T_1<19\)), \(h_4\le9/2\) (using \(P_4<19-h_4\)),
\(h_2\le6\) (using \(P_2\le5/2\) and \(T_2<19\)), and \(h_3\le8\) (using
\(P_3\le17/2\) and \(T_3\le9/2\)). Thus any counterexample \(h\) must lie in the
initial box
\[
  \bigl[0,5/2\bigr]\times\bigl[0,6\bigr]\times\bigl[0,8\bigr]\times\bigl[0,9/2\bigr].
\]

The certificate
\path{supplement/scalar-schedules/certificates/four-step-cover.json} rules out
this initial box by a complete binary covering tree of \(21\) boxes (\(10\)
bisections and \(11\) rejected leaves, of maximum depth \(5\)) whose endpoints
are outward-rounded integer multiples of \(10^{-6}\). On each box, three interval
propagation rules are applied:
\begin{enumerate}
\item the sum bounds \(39/4\le S<19\) tighten each coordinate interval using the
  opposite endpoints of the other three coordinates;
\item upper bounds \(\bar P_i,\bar T_i\) in \eqref{sc-eq:four-necessary} tighten
  \(h_i\le1+(221/1000)(1+\bar P_i)\sqrt{1+2\bar T_i}\);
\item for each product inequality in \eqref{sc-eq:four-products} with root
  \(r_0\in\{1,5/4\}\), if the minimum distances \(m_i\) from the four coordinate
  intervals to \(r_0\) have product exceeding the right-hand side, the box is
  rejected, and otherwise \(|h_i-r_0|\) is bounded by the threshold divided by
  \(\prod_{j\ne i}m_j\) whenever \(\prod_{j\ne i}m_j>0\).
\end{enumerate}
The verifier \path{supplement/scalar-schedules/verify.py} replays all interval
contractions and rejections in exact integer and rational arithmetic and checks
that the \(11\) rejected leaves cover the initial box, completing the proof of
Proposition~\ref{sc-prop:short}.
