\section{Lower bounds for nonnegative schedules}
\label{nn:section}

We adapt the backward-trajectory and adjacent-coordinate construction of Ye and
Liu~\cite[Lemmas~2.2, 3.1, and 3.2; Appendix~A]{yl-silver}, which builds on the
checkpoint constructions of Ma and Chen~\cite[Theorem~4.1]{mc} and Jung, Cho,
and Yun~\cite[Section~2]{jcy}. Given a nonnegative schedule, selecting \(q\)
large ``checkpoint'' steps \(b_1,\ldots,b_q\) partitions the remaining steps
into \(q\) intervening gaps of sums \(S_1,\ldots,S_q\) and a terminal gap of sum
\(T\). Each pair \((S_i,b_i)\) is realized by a two-dimensional local block that
transfers activity from coordinate \(i\) to coordinate \(i+1\), producing a
globally \(1\)-smooth convex instance in \(\R^{q+1}\). By choosing an arcsine
turning profile whose parameters depend on the checkpoint size \(b_i\), we
obtain a transfer kernel with leading factor \(c(b)=1+\pi^2/(4\log b)+o((\log b)^{-1})\),
which together with our weighted splitting potential and finite checkpoint
insertion yields the following theorem (with \(s,D,\kappa_0,a_+\) as in
Section~1).

\begin{theorem}[Joint horizon--dimension bound for nonnegative schedules]
\label{nn:joint}
There exist positive constants \(c,C,C_d,N_0\) such that for all \(N\ge N_0\)
and \(d\ge C_d\log N\), writing \(L=\log N\),
\begin{equation}
  V^+_{N,d}\ge cN^{-s}L^{-\kappa_0}
  \exp\left\{-a_+\frac{L^2}{d}-C\frac{L^3}{d^2}\right\}.
  \label{nn:joint-bound}
\end{equation}
Moreover, for every \(N\ge1\),
\begin{equation}
  V^+_{N,N+1}\ge cN^{-s}[\log(N+2)]^{-\kappa_0}.
  \label{nn:full-dimension}
\end{equation}
\end{theorem}

\subsection{Arcsine turning and smooth convex realization}

Consider a smooth curve \(v(q)=(P(q),-q)\) in the fourth quadrant of \(\R^2\)
for \(q\in[0,1]\). When \(P\) is strictly decreasing and strictly concave, the
convex body \(\mathcal K_0=\operatorname{conv}\bigl(\{0\}\cup v([0,1])\bigr)\)
has outward normal \(n(q)=(1,-M(q))\) at each interior point \(v(q)\)
(\(0<q<1\)), where \(M(q)=-P'(q)>0\), so a point \(r\) projects orthogonally
onto \(\mathcal K_0\) at \(v(q)\) (\(0<q<1\)) if and only if
\(r=v(q)+\tau n(q)\) for some \(\tau\ge0\). The next lemma constructs a
gradient-descent trajectory backwards from \(v(1)=(\epsilon,-1)\) along these
normal rays and bounds the total step mass spent while \(q>0\).

\begin{lemma}[Discrete turning along a normal-cone arc]
\label{nn:turning}
Let \(P:[0,1]\to(0,\infty)\) be smooth with \(P(1)=\epsilon>0\), and set
\[
  v(q)=\bigl(P(q),-q\bigr),
  \qquad
  M(q)=-P'(q),
  \qquad
  \omega(q)=P(q)M(q)-q.
\]
Suppose \(M>0\), \(\omega>0\), and \(\omega'\ge0\) on \([0,1]\). For every
finite list of nonnegative steps, there exists a backward trajectory ending at
\(v(1)\) whose gradient at each iterate is its Euclidean projection onto
\(\operatorname{conv}\bigl(\{0\}\cup v([0,1])\bigr)\), with arc parameters \(q\)
nonincreasing along the backward trajectory. If \(H_{\rm turn}\) denotes the sum
of all steps whose projected gradient \(v(q)\) has \(q>0\), then
\begin{equation}
  \log(1+H_{\rm turn})
  \le I:=\int_0^1\frac{1+\omega'(q)+M(q)^2}{\omega(q)}\,dq.
  \label{nn:turning-bound}
\end{equation}
\end{lemma}

\begin{proof}
Differentiating \(\omega=PM-q\) gives \(PM'=1+M^2+\omega'>0\), so \(M'>0\) and
\(P''=-M'<0\). By strict concavity of \(P\), the vector \(n(q)=(1,-M(q))\) is an
outward normal to \(\operatorname{conv}\bigl(\{0\}\cup v([0,1])\bigr)\) at
\(v(q)\): its inner product with \(v(q)-v(\tilde q)\) is nonnegative by the
tangent inequality for \(P\), and its inner product with \(v(q)-0\) is
\(P(q)+qM(q)>0\).

Suppose the current backward iterate is \(r=v(Q)+\tau_Qn(Q)=(u,-y)\) with
\(Q\in(0,1]\) and \(\tau_Q\ge0\). To take a backward step \(r_{\rm new}=r+hv(q)\)
that lies on the normal ray \(v(q)+\tau_{\rm new}n(q)\) at some \(q\in[0,Q]\),
we require \(r+(h-1)v(q)=\tau_{\rm new}n(q)\), which equates to
\[
  h=\frac{(Q-q)+\bigl(P(q)-P(Q)\bigr)M(q)+\tau_Q\bigl(M(Q)-M(q)\bigr)}{\omega(q)}
  =:h(q).
\]
As \(q\) decreases from \(Q\) to \(0\), \(h(q)\) is continuous, nonnegative, and
satisfies \(h(Q)=0\). For any prescribed step \(0\le h<h(0)\), the intermediate
value theorem supplies a root \(q\in(0,Q]\) with \(h(q)=h\). At this root,
\(h\omega(q)=y-uM(q)+\omega(q)\) and \(r+hv(q)=v(q)+\tau_{\rm new}n(q)\) with
\[
  \tau_{\rm new}=u+(h-1)P(q)\ge\tau_Q\ge0,
\]
because \(h\omega(q)\ge(P(q)-P(Q))M(q)\) and \(\omega(q)\le P(q)M(q)\) imply
\(hP(q)\ge P(q)-P(Q)\). If instead \(h\ge h(0)\), we set \(q=0\); then
\(y\le M(0)[u+(h-1)P(0)]\), so the residual \(r+hv(0)-v(0)\) is a nonnegative
linear combination of \((1,-M(0))\) and \((1,0)\) (and hence lies in the normal
cone to \(\operatorname{conv}(\{0\}\cup v([0,1]))\) at \(v(0)\)), and all
earlier steps remain at \(q=0\). Starting from \(r_{\rm end}=v(1)=(\epsilon,-1)\) (where \(Q=1\) and
\(\tau_1=0\)), every backward iterate satisfies \(u\ge\epsilon\), \(y\ge1\), and
\(y/u\le1/\epsilon\).

At each curved step (\(q>0\)), the relation
\(h\omega(q)=u[M(Q)-M(q)]-\omega(Q)+\omega(q)\le u[M(Q)-M(q)]\) gives
\[
  \frac{u_{\rm new}}{u}
  =1+\frac{hP(q)}{u}
  \le1+\frac{P(q)}{\omega(q)}\bigl[M(Q)-M(q)\bigr].
\]
Viewing \(P\) and \(\omega\) as functions of \(m=M(q)\) (since \(M'>0\)), choose
a positive function \(B(m)\) satisfying \(B'(m)/B(m)=P(q)/\omega(q)\). Direct
differentiation gives
\[
  \frac{B''(m)}{B(m)}
  =\frac{P^2M'-M\omega-P\omega'}{\omega^2M'}
  =\frac{P+qM}{\omega^2M'}>0,
\]
so \(B\) is strictly convex in \(m\). By the tangent inequality for \(B\),
\[
  \frac{u_{\rm new}}{u}
  \le1+\frac{B'(m)}{B(m)}(M(Q)-m)
  \le\frac{B(M(Q))}{B(M(q))}.
\]
Multiplying these bounds over all curved backward steps telescopes the right-hand
side to at most \(B(M(1))/B(M(0))\), while the first coordinate increases from
\(\epsilon\) to at least \(\epsilon(1+H_{\rm turn})\). Therefore
\[
  \log(1+H_{\rm turn})
  \le\log\frac{B(M(1))}{B(M(0))}
  =\int_0^1\frac{P(q)M'(q)}{\omega(q)}\,dq=I.\qedhere
\]
\end{proof}

\begin{lemma}[Arcsine two-dimensional transfer block]
\label{nn:arc}
For \(0<\epsilon,\gamma\le1/2\), set
\[
  c_{\rm arc}=\sqrt{1+2\gamma+\epsilon^2},
  \qquad
  a_{\rm arc}
  =8\exp\left\{\frac{\pi^2(1+\epsilon^2)}{4\gamma}+1\right\}\epsilon^{-4}.
\]
For any finite list of nonnegative gap steps with sum \(S\), any following
checkpoint step \(\beta\ge1+\epsilon^{-2}\), and any offset
\(C_{\rm off}\ge c_{\rm arc}a_{\rm arc}/2\), there exists a nonnegative convex
\(1\)-smooth function \(f:\R^2\to\R\) whose gradient-descent trajectory starting
at \((1,0)\) traverses the gap and checkpoint to end at \((U,Y+G)\), where
\[
  G=\frac{\beta}{c_{\rm arc}S+\epsilon\beta+C_{\rm off}},
  \qquad U,Y\ge0.
\]
Moreover, \(f\) vanishes identically on both rectangles
\(\{z_1\le0,\ z_2\ge0\}\) and \(\{z_1\le U,\ z_2\ge Y\}\); during the gap, the
first coordinate decreases while remaining at least \(U\), and the second
coordinate increases from \(0\) to \(Y\).
\end{lemma}

\begin{proof}
Set \(C=1+\epsilon^2\) and \(A_\epsilon=\arcsin(C^{-1/2})<\pi/2\), and define
\(\omega,P:[0,1]\to(0,\infty)\) by
\[
  \omega(q)=\frac{\gamma}{A_\epsilon\sqrt{C-q^2}},
  \qquad
  P(q)^2=C-q^2+\frac{2\gamma}{A_\epsilon}
        \bigl[A_\epsilon-\arcsin(q/\sqrt C)\bigr].
\]
Then \(P(1)=\epsilon\), \(P(0)=c_{\rm arc}\), \(-PP'=q+\omega\),
\(\omega'\ge0\), and \(\int_0^1\omega(q)\,dq=\gamma\), so Lemma~\ref{nn:turning}
applies. Using \(M=(q+\omega)/P\) and \(P^2\ge C-q^2\), we bound the three parts
of the integral \(I\) in \eqref{nn:turning-bound}:
\[
  \int_0^1\left(\frac1\omega+\frac{q^2}{\omega P^2}\right)dq
  \le\frac{C A_\epsilon^2}{\gamma},
  \qquad
  \int_0^1\frac{\omega'}{\omega}\,dq=\log\frac{\sqrt C}{\epsilon},
  \qquad
  \int_0^1\frac{2q+\omega}{P^2}\,dq
  \le\log\frac{c_{\rm arc}^2}{\epsilon^2}.
\]
Since \(c_{\rm arc}^2\sqrt C\le\frac94\cdot\frac{\sqrt5}{2}<e\) and
\(A_\epsilon<\pi/2\), we obtain
\[
  I<\frac{\pi^2(1+\epsilon^2)}{4\gamma}+1+3\log\frac1\epsilon.
\]

Apply Lemma~\ref{nn:turning} to the gap steps. Writing \(v(q_j)\) for the
projected gradients along the gap, set \(P_{\rm sum}=\sum h_jP(q_j)\le c_{\rm arc}S\)
and \(Q_{\rm sum}=\sum h_jq_j\le H_{\rm turn}\). Define the scale factor and
translation
\[
  \rho=\bigl(c_{\rm arc}S+\epsilon\beta+C_{\rm off}\bigr)^{-1},
  \qquad
  r_0=(\epsilon+P_{\rm sum},-1-Q_{\rm sum}),
  \qquad
  z_\circ=(1,0)-\rho r_0.
\]
Let \(\mathcal K\) be the convex hull of \(0\) and the finitely many gradients
\(v(q_j)\) used (including \(v(1)=(\epsilon,-1)\)), and define \(f:\R^2\to\R\) as
the Moreau envelope of the support function of \(\rho\mathcal K\) centered at
\(z_\circ\):
\[
  f(z)=\max_{g\in\rho\mathcal K}
       \left\{\ip{g}{z-z_\circ}-\frac12\norm g^2\right\}.
\]
The unique maximizer is \(\nabla f(z)=\Pi_{\rho\mathcal K}(z-z_\circ)\), which is
\(1\)-Lipschitz and cocoercive by the projection variational inequality, so \(f\)
is convex and \(1\)-smooth. By construction of \(z_\circ\), the scaled backward
trajectory from \((1,0)\) under the gap steps and checkpoint \(\beta\) has
gradients \(\rho v(q_j)\) and \(\rho v(1)\).

Since \(1+H_{\rm turn}\le e^I<\frac18\epsilon a_{\rm arc}\), we have
\(C_{\rm off}\ge\frac12 c_{\rm arc}a_{\rm arc}\ge\epsilon+(1+H_{\rm turn})/\epsilon\).
For every retained gradient \(v(q)=(P(q),-q)\),
\[
  \ip{v(q)}{z_\circ}
  \ge\rho P(q)\left[C_{\rm off}-\epsilon-\frac{1+H_{\rm turn}}{\epsilon}\right]
  \ge0.
\]
Because \(P(q)>0\) and \(-q\le0\), every linear form \(\ip{g}{z-z_\circ}\)
(\(g\in\rho\mathcal K\)) is nonpositive on \(\{z_1\le0,\ z_2\ge0\}\), so \(f=0\)
there. Just before the checkpoint \(\beta\), the iterate is
\((1-\rho P_{\rm sum},\rho Q_{\rm sum})\); after the checkpoint \(\beta\) with
gradient \(\rho(\epsilon,-1)\), the iterate is \((U,Y+G)\) where
\[
  U=1-\rho(P_{\rm sum}+\epsilon\beta)\ge0,
  \qquad
  Y=\rho Q_{\rm sum}\ge0,
  \qquad
  G=\rho\beta.
\]
At \((U,Y)\), every retained gradient satisfies
\[
  \ip{v(q)}{(U,Y)-z_\circ}
  =\rho\bigl[(1-\beta)\epsilon P(q)+q\bigr]\le0
\]
because \(q/P(q)\le1/\epsilon\) and \(\beta\ge1+\epsilon^{-2}\). Thus \(f=0\) on
\(\{z_1\le U,\ z_2\ge Y\}\) as well, and the signs \((+,-)\) of the gradients
give the stated coordinate monotonicity.
\end{proof}

Fix \(C_0=\pi^2/4\) and \(B_*=\exp(4096)\). For \(b\ge B_*\), define the
size-dependent turning coefficient, additive error, and transfer kernel by
\begin{equation}
  c(b)=1+\frac{C_0}{\log b}
         +\frac{24C_0\log\log b}{(\log b)^2},
  \qquad
  e(b)=\frac2{(\log b)^4},
  \qquad
  K_b(S)=\frac{c(b)(a+S)}b+e(b),
  \label{nn:kernel}
\end{equation}
where the fixed offset \(a\ge1\) will be chosen in Lemma~\ref{nn:scalar}.

\begin{lemma}[Adjacent-coordinate chaining and kernel realization]
\label{nn:realization}
For every \(a\ge1\), every nonnegative schedule, and every selection of \(q\)
checkpoints \(b_1,\ldots,b_q\ge B_*\) with intervening gap sums
\(S_1,\ldots,S_q\) and final gap sum \(T\), there is an admissible function
\(F\in\mathcal F_{q+1}\) with initial point \(e_1\), minimizer \(0\), and
terminal value
\begin{equation}
  F(x_N)-F(0)=\frac1{4(1+T)}\prod_{i=1}^q K_{b_i}(S_i)^{-2}
  \label{nn:objective}
\end{equation}
(where the empty product for \(q=0\) is \(1\)). Moreover, \(c(b)\) and \(e(b)\)
are decreasing on \([B_*,\infty)\) with \(c(b)\le5/4\), and writing
\(\Delta(b)=e(b)b/c(b)\) and \(B(b)=b-\Delta(b)\), we have
\begin{equation}
  0<\Delta(b)<\frac b{50},
  \qquad
  \Delta(b)\le\frac{3B(b)}{[\log B(b)]^4}.
  \label{nn:moved-mass}
\end{equation}
\end{lemma}

\begin{proof}
For \(t=\log b\ge4096\), set \(\epsilon=t^{-4}\) and
\(\gamma=C_0/(t-22\log t)\) in Lemma~\ref{nn:arc}. Since \(22\log t/t<1/20\), we
have
\[
  a_{\rm arc}
  =8e\,\frac b{t^6}\exp\bigl\{(t-22\log t)t^{-8}\bigr\}
  <\frac{24b}{t^6}
\]
and
\[
  c(b)-1-\gamma-\frac{\epsilon^2}{2}
  =\frac{C_0\log t}{t^2}\left(24-\frac{22}{1-22\log t/t}\right)-\frac1{2t^8}>0.
\]
Hence \(c_{\rm arc}=\sqrt{1+2\gamma+\epsilon^2}\le1+\gamma+\epsilon^2/2<c(b)\le5/4\),
and \(c_{\rm arc}a_{\rm arc}+\epsilon b\le2b/t^4=e(b)b\). Also
\(b/2\ge1+t^8=1+\epsilon^{-2}\) holds for all \(t\ge4096\), and
\(\Delta(b)/b\le2/t^4\) implies \(B(b)\ge49b/50\) and \eqref{nn:moved-mass}.

To chain \(q\) blocks with a global smoothness factor of \(1/2\), apply
Lemma~\ref{nn:arc} to block \(i\) with halved steps \(S=S_i/2\),
\(\beta=b_i/2\), and offset
\[
  C_{{\rm off},i}
  =\frac12\bigl[c(b_i)(a+S_i)+e(b_i)b_i-c_{{\rm arc},i}S_i-\epsilon_i b_i\bigr]
  \ge\frac12 c_{{\rm arc},i}a_{{\rm arc},i}.
\]
The resulting block gain is \(G_i=K_{b_i}(S_i)^{-1}\). Let \(f_i,U_i,Y_i\) be
the local function and coordinates from Lemma~\ref{nn:arc}, and define the
scales \(A_1=1\), \(\ell_1=0\), \(A_{i+1}=A_iG_i\), \(\ell_{i+1}=A_iY_i\), and
\[
  F_i(x)=A_i^2 f_i\left(\frac{x_i-\ell_i}{A_i},\frac{x_{i+1}}{A_i}\right).
\]
Let \(H_\delta:\R\to[0,\infty)\) be \(0\) on \((-\infty,0]\), \(z^2/2\) on
\([0,\delta]\), and \(\delta z-\delta^2/2\) on \([\delta,\infty)\), where
\(\delta=A_{q+1}/(1+T)\). Set
\[
  F(x)=\frac12\sum_{i=1}^q F_i(x)+\frac12 H_\delta(x_{q+1}-\ell_{q+1}).
\]
Because each coordinate \(x_j\) appears in at most two summands, the factor
\(1/2\) makes \(F\) globally convex and \(1\)-smooth on \(\R^{q+1}\), with
\(F(0)=\min F=0\) since \(\ell_i\ge0\).

Starting from \(x_0=e_1\), before block \(i\)'s checkpoint its output coordinate
\(x_{i+1}\) is at most \(\ell_{i+1}\), keeping block \(i+1\) inside its first
zero rectangle \(\{z_1\le0,\ z_2\ge0\}\). At checkpoint \(i\), \(x_{i+1}\) jumps
to \(\ell_{i+1}+A_{i+1}\), so block \(i+1\) starts at normalized input \((1,0)\),
and throughout its subsequent evolution \(x_{i+1}\) remains at least
\(\ell_{i+1}+A_{i+1}U_{i+1}\ge\ell_{i+1}\), keeping block \(i\) inside its
second zero rectangle \(\{z_1\le U_i,\ z_2\ge Y_i\}\). Thus at every step at
most one term of \(F\) is active, and the factor \(1/2\) in \(F\) halves the
effective steps, matching the local trajectories. During the terminal gap \(T\),
\(x_{q+1}-\ell_{q+1}\) decreases from \(A_{q+1}\) to
\(A_{q+1}-\delta T/2=\delta(1+T/2)\ge\delta\), remaining on the affine branch of
\(H_\delta\) and ending with objective value
\(\frac12 H_\delta(\delta(1+T/2))=A_{q+1}^2/[4(1+T)]\), which is
\eqref{nn:objective}.
\end{proof}

\subsection{The critical splitting potential}

For \(0\le\theta\le\log4\), define the shifted exponent and logarithmic
parameters
\[
  \begin{gathered}
    \chi_0=e^\theta,\quad z_0=\sqrt{1+\chi_0},\quad \rho=1+z_0,\quad
    p=p_\theta=\log_2\rho,\quad \nu=\frac1p,\\
    D_{\chi_0}=2z_0\rho\log2,\qquad
    A=A_\theta=\frac{C_0\chi_0}{D_{\chi_0}p^2},\qquad
    \kappa_\theta=p_\theta A_\theta.
  \end{gathered}
\]
Fix \(H_0=e^{1024}\), write \(\ell(z)=\log(H_0+z)\), and define the potentials
\begin{equation}
  \begin{aligned}
    \phi_\theta(z)&=z^\nu\ell(z)^{-A}
      \exp\left\{\frac{16(\log\ell(z)+1)}{\ell(z)}\right\},\\
    \psi_\theta(z)&=C_3\phi_\theta(z)\ell(z)^{-4\nu},
    \qquad \phi_\theta(0)=\psi_\theta(0)=0,
  \end{aligned}
  \label{nn:potential}
\end{equation}
where the constant \(C_3>0\) is chosen in Lemma~\ref{nn:properties}. Write
\(\widehat c(t)=1+C_0/t+24C_0\log t/t^2\) and
\(\delta_*=-\widehat c'(4096)/\widehat c(4096)>0\), and extend \(e^\theta c(B)\)
to a \(C^1\) and piecewise-\(C^2\) function on \((0,\infty)\) by
\begin{equation}
  \chi_\theta(B)=
  \begin{cases}
    e^\theta c(B), & B\ge B_*,\\
    e^\theta c(B_*)(B_*/B)^{\delta_*}, & 0<B<B_*.
  \end{cases}
  \label{nn:chi}
\end{equation}

\begin{lemma}[Properties of the splitting potentials and coefficient]
\label{nn:properties}
Uniformly for \(\theta\in[0,\log4]\):
\begin{enumerate}
\item[(i)] The functions \(\phi_\theta\) and \(\psi_\theta\) are strictly
  increasing and concave on \([0,\infty)\), their logarithmic derivatives
  \(zf'(z)/f(z)\) exceed \(1/2\), the ratio \(\phi_\theta(z)/z^\nu\) is strictly
  decreasing, and
  \begin{equation}
    -\frac{z\psi_\theta''(z)}{\psi_\theta'(z)}
    \le1-\frac9{16}.
    \label{nn:charge-curvature}
  \end{equation}
\item[(ii)] The elasticity \(E(B)=1-d\log\chi_\theta(B)/d\log B\) is
  nonincreasing and satisfies \(E(B)\ge1\) for all \(B>0\), and
  \begin{equation}
    e^\theta\bigl[c(b)-e(b)\bigr]\le\chi_\theta(B(b))
    \qquad(b\ge B_*).
    \label{nn:inflation}
  \end{equation}
\item[(iii)] There is a constant \(C_3>0\), independent of \(\theta\), such that
  \begin{equation}
    \phi_\theta(\Delta(b))\le\psi_\theta(B(b))
    \qquad(b\ge B_*).
    \label{nn:charge}
  \end{equation}
\end{enumerate}
\end{lemma}

\begin{proof}
(i) Since \((1+\sqrt2)^4>2^5\) and \((1+\sqrt5)^4<2^7\), we have \(5/4<p<7/4\)
and \(4/7<\nu<4/5\). Moreover,
\begin{equation}
  \frac{10\chi_0}{D_{\chi_0}p^2}<2.
  \label{nn:parameter-bound}
\end{equation}
Indeed, with \(z=\sqrt{1+\chi_0}\in[\sqrt2,\sqrt5]\), the left-hand side of
\eqref{nn:parameter-bound} is \(5\log2\,(1-1/z)/[\log(1+z)]^2\). For
\(z\le7/4\), using \(\log2<7/10\) and
\(\log(1+\sqrt2)>2(u+u^3/3+u^5/5)=(254\sqrt2-346)/15>22/25\) (where
\(u=\sqrt2-1\)) bounds it by \(1875/968<2\); for \(z\ge7/4\), using
\(\log(11/4)>1\) and \(1-1/\sqrt5<553/1000\) bounds it by \(3871/2000<2\). Thus
\(A<\pi^2/20<1/2\).

Both \(\phi_\theta\) and \(\psi_\theta/C_3\) have the form
\(f(z)=z^\nu\ell(z)^{-\alpha}\exp\{16(\log\ell(z)+1)/\ell(z)\}\) with
\(\alpha\in\{A,A+4\nu\}\subset(0,4)\). Put \(v=z/(H_0+z)\in(0,1)\) and
\(h(J)=\alpha/J+16\log J/J^2\). For \(J=\ell(z)\ge1024\), we have
\(0<h(J)<1/200\) and \(0<-h'(J)<1/200\). The logarithmic derivative
\(q(z)=zf'(z)/f(z)\) satisfies
\[
  q(z)=\nu-vh(\ell),
  \qquad
  zq'(z)=-v(1-v)h(\ell)-v^2h'(\ell).
\]
Consequently \(1/2<q<4/5\), \(zq'<1/200\), and
\(z^2f''/f=q^2-q+zq'<-4/25+1/200<0\), proving strict increase, concavity, and
decrease of \(\phi_\theta(z)/z^\nu\). Since \(zq'\ge-h/4\), we also have
\(1+z\psi_\theta''/\psi_\theta'=q+zq'/q>4/7-1/200-1/400>9/16\), which is
\eqref{nn:charge-curvature}.

(ii) For \(t\ge4096\),
\[
  \widehat c'(t)=-\frac{C_0}{t^2}+\frac{24C_0(1-2\log t)}{t^3}<0,
  \qquad
  \widehat c''(t)=\frac{2C_0}{t^3}+\frac{24C_0(6\log t-5)}{t^4},
\]
and \(|\widehat c'(t)|\le2C_0/t^2\), so
\(\widehat c''\widehat c-(\widehat c')^2\ge2C_0/t^3-4C_0^2/t^4>0\). Hence
\(E(B)=1-\widehat c'(\log B)/\widehat c(\log B)\ge1\) is decreasing on
\([B_*,\infty)\) and constant on \((0,B_*]\). Since \(B(b)\le b\) and \(\chi_\theta\)
is decreasing, \(e^\theta[c(b)-e(b)]\le e^\theta c(b)\le\chi_\theta(B(b))\).

(iii) By \eqref{nn:moved-mass} and \eqref{nn:potential}, as \(b\to\infty\) we have
\(\phi_\theta(\Delta(b))/\phi_\theta(B(b))\sim2^\nu[\log B(b)]^{-4\nu}\)
uniformly in \(\theta\in[0,\log4]\), so a single constant \(C_3>0\) satisfies
\eqref{nn:charge} for all \(b\ge B_*\) and all \(\theta\in[0,\log4]\).
\end{proof}

\begin{lemma}[Critical two-variable splitting inequality]
\label{nn:scalar}
With \(C_3\) fixed as in Lemma~\ref{nn:properties}, there exists a threshold
\(a\ge3B_*\) such that for every \(\theta\in[0,\log4]\),
\begin{equation}
  x,y\ge a,\quad B>0,\quad w=x+y+B-a,\quad
  wB=\chi_\theta(B)xy
  \quad\Longrightarrow\quad
  \phi_\theta(w)+\psi_\theta(B)\le\phi_\theta(x)+\phi_\theta(y).
  \label{nn:scalar-relation}
\end{equation}
\end{lemma}

\begin{proof}
We begin with the parameterized silver scalar inequality~\cite[Lemma~3.9 and
Appendix~B.6]{yl-silver} (see also~\cite[Lemma~C.4]{jcy}): for
\(p=\log_2(1+\sqrt{1+\chi_0})\),
\begin{equation}
  t^p+(1-t)^p+\chi_0[t(1-t)]^p\le1
  \qquad(0\le t\le1),
  \label{nn:silver-scalar}
\end{equation}
with equality on \((0,1)\) if and only if \(t=1/2\). Indeed, on \((0,1/2)\) the
derivative of the left-hand side has the sign of
\(g(t)=(1-t)^{1-p}-t^{1-p}+\chi_0(1-2t)\), which is strictly concave, tends to
\(-\infty\) as \(t\to0^+\), and satisfies \(g(1/2)=0\) and
\(g'(1/2)=2^{p+1}(p+1-2^p)<0\); hence the left-hand side of
\eqref{nn:silver-scalar} decreases from \(1\) at \(t=0\) to a minimum and then
increases back to \(1\) at \(t=1/2\).

Assume without loss of generality that \(a\le x\le y\). Since \(x\ge a>0\), we
have \(y<w=x+y+B-a\le x+y+B\). Dividing \(wB=\chi_\theta(B)xy\) by \(y\) and
using \(x\le y\) gives
\[
  B<\chi_\theta(B)x=\frac{wB}{y}\le B\left(\frac xy+1+\frac By\right)
   \le B\left(2+\frac Bx\right),
\]
so \(\chi_\theta(B)x^2\le B(2x+B)\), which yields
\[
  \frac{B}{\chi_\theta(B)}\le x\le\frac{1+\sqrt{1+\chi_\theta(B)}}{\chi_\theta(B)}B.
\]
Since \(\chi_\theta(B)\ge1\), the second inequality forces
\(B\ge a/(1+\sqrt2)\), so choosing \(a\) large makes \(B\) exceed any required
threshold. Thereafter \(\chi_\theta(B)\le5\) and \(B/5\le x\le(1+\sqrt2)B\). If
\(y/x\ge10^5\), concavity of \(\phi_\theta\) and decrease of
\(\phi_\theta(z)/z^\nu\) give
\[
  \phi_\theta(w)-\phi_\theta(y)
  \le\phi_\theta'(y)(x+B)
  \le6\nu\frac xy\phi_\theta(y)
  \le6\nu\left(\frac yx\right)^{\nu-1}\phi_\theta(x)
  <\frac12\phi_\theta(x).
\]
Since \(\phi_\theta(x)\ge\phi_\theta(B/5)\ge\phi_\theta(B)/5\), this leaves a
margin
\(\phi_\theta(x)+\phi_\theta(y)-\phi_\theta(w)>\frac12\phi_\theta(x)\ge\frac1{10}\phi_\theta(B)\),
whereas \(\psi_\theta(B)/\phi_\theta(B)=C_3\ell(B)^{-4\nu}\to0\) uniformly in
\(\theta\) as \(B\to\infty\). Thus \(\psi_\theta(B)\le\frac1{10}\phi_\theta(B)\)
for large \(B\), proving \eqref{nn:scalar-relation} when \(y/x\ge10^5\).

On the compact ratio range \(1\le y/x\le10^5\), set \(T=\log B\), \(X=x/B\),
\(Y=y/B\), and
\[
  Z=\sqrt{(X+Y)^2+4\chi_0XY},
  \qquad
  W=\frac{X+Y+Z}{2}.
\]
The positive root \(w_0\) of \(w_0^2=(x+y)w_0+\chi_\theta(B)xy\) satisfies
\(w_0\ge w\) and
\[
  \frac{w_0}{B}
  =W+\frac{C_0\chi_0XY}{TZ}
    +\frac{24C_0\chi_0XY\log T}{T^2Z}+O(T^{-2}).
\]
Combining this with the asymptotic expansion of \(\phi_\theta(Bt)/\phi_\theta(B)\)
as \(T=\log B\to\infty\) yields, uniformly for
\(1/5\le X\le1+\sqrt2\) and \(X\le Y\le10^5X\),
\begin{equation}
  \frac{\phi_\theta(x)+\phi_\theta(y)-\phi_\theta(w_0)}{\phi_\theta(B)}
  =F_0+\frac{F_1}{T}+\frac{\log T}{T^2}F_2+O(T^{-2}),
  \label{nn:scalar-expansion}
\end{equation}
where
\[
  \begin{gathered}
    F_0=X^\nu+Y^\nu-W^\nu,\qquad
    S=W^\nu\log W-X^\nu\log X-Y^\nu\log Y,\qquad
    J=\chi_0\nu W^{\nu-1}\frac{XY}{Z},\\
    F_1=AS-C_0J,\qquad
    F_2=16S-24C_0J.
  \end{gathered}
\]
Setting \(R=(X^\nu+Y^\nu)^{1/\nu}\) and \(t=X^\nu/(X^\nu+Y^\nu)\) in
\eqref{nn:silver-scalar} gives \(R^2\ge(X+Y)R+\chi_0XY\), which is equivalent to
\(F_0\ge0\) with equality if and only if \(X=Y\). Writing \(X=Me^{-r}\) and
\(Y=Me^r\) near the diagonal \(r=0\) gives \(F_0=M^\nu G(r)\) with
\(G(0)=G'(0)=0\) and \(G''(0)=2\nu(\nu-1/z_0)>0\). At \(r=0\), we have
\(S=2M^\nu\log\rho\), \(J=\chi_0\nu M^\nu/(z_0\rho)\), and hence \(F_1=0\) by the
choice of \(A=C_0\chi_0/(D_{\chi_0}p^2)\). Since \(F_1\) is smooth and even in
\(r\), \(|F_1|\le Cr^2\) near \(r=0\), while \eqref{nn:parameter-bound} gives
\[
  F_2(M,0)=2M^\nu\log\rho\left(16-\frac{24C_0\chi_0}{D_{\chi_0}p^2}\right)
  >2M^\nu\log\rho\left(16-\frac{6\pi^2}{5}\right)>0.
\]
Thus \(F_0+F_1/T\ge0\) on a neighborhood of \(X=Y\) for large \(T\), where the
positive term \((\log T/T^2)F_2\) dominates \(O(T^{-2})\); outside this
neighborhood, \(F_0\) is bounded below by a positive constant. Hence
\(\phi_\theta(x)+\phi_\theta(y)-\phi_\theta(w_0)\ge c\phi_\theta(B)\log T/T^2\),
which dominates \(\psi_\theta(B)=C_3\phi_\theta(B)\ell(B)^{-4\nu}\) since
\(4\nu>16/7>2\). Choosing \(a\) sufficiently large completes the proof.
\end{proof}

\subsection{Weighted subset splitting with fixed gaps}

Given \(m\) candidate checkpoints \(B_1,\ldots,B_m\) separated by \(m+1\) fixed
nonnegative gaps \(g_0,\ldots,g_m\), any selected subset
\(T\subseteq\{1,\ldots,m\}\) partitions the unselected candidates and fixed gaps
into the gap sums \(s_i(T)\) preceding each \(i\in T\) and a final gap sum
\(s_{\rm tail}(T)\). The following lemma extends the tight-set splitting
argument of Jung--Cho--Yun~\cite[Section~3 and Appendix~C]{jcy} and Ye--Liu~\cite[Lemma~3.7
and Appendix~B.4]{yl-silver} to size-dependent coefficients and concave
potentials.

\begin{lemma}[Weighted splitting inequality]
\label{nn:weighted}
Let \(\phi,\psi:[0,\infty)\to[0,\infty)\) be increasing concave functions that
are continuous on \([0,\infty)\) with \(\phi(0)=\psi(0)=0\), are \(C^2\) with
positive first derivatives on \((0,\infty)\), and satisfy
\(-z\psi''(z)/\psi'(z)\le1-r\) for some \(r>1/2\).
Let \(\chi:(0,\infty)\to(0,\infty)\) be \(C^1\) and piecewise \(C^2\) such that
\(E(B)=1-d\log\chi(B)/d\log B\ge1\) is nonincreasing and \(B/\chi(B)\) increases
from \(0\) to \(\infty\). Assume the scalar implication
\eqref{nn:scalar-relation} holds. For any \(g_0,\ldots,g_m\ge0\),
\(B_1,\ldots,B_m>0\), and \(\Lambda\ge a\), define
\[
  C_\Lambda(T)=\bigl(\Lambda+s_{\rm tail}(T)\bigr)
       \prod_{i\in T}\frac{\chi(B_i)\bigl(a+s_i(T)\bigr)}{B_i},
  \qquad
  W=C_\Lambda(\varnothing)
   =\Lambda+\sum_{j=0}^m g_j+\sum_{i=1}^m B_i.
\]
If \(\min_{T\subseteq\{1,\ldots,m\}}C_\Lambda(T)=W\), then
\begin{equation}
  \phi(W)+\sum_{i=1}^m\psi(B_i)
  \le\sum_{j=0}^{m-1}\phi(a+g_j)+\phi(\Lambda+g_m).
  \label{nn:weighted-bound}
\end{equation}
\end{lemma}

\begin{proof}
We induct on \(m\); for \(m=0\) equality holds in \eqref{nn:weighted-bound}. For
\(m\ge1\) and fixed \(g_0,\ldots,g_m\), maximize the left-hand side of
\eqref{nn:weighted-bound} over \((B_1,\ldots,B_m)\in[0,\infty)^m\) subject to
\(C_\Lambda(T)\ge W\) for all \(T\subseteq\{1,\ldots,m\}\) (cleared of
denominators by multiplying by \(\prod_{i\in T}B_i/\chi(B_i)\)). The singleton
constraints \(WB_i\le\chi(B_i)x_iy_i\) (where \(x_i\) is \(a\) plus the mass
before \(i\) and \(y_i\) is \(\Lambda\) plus the mass after \(i\), so \(W>y_i\))
bound \(B_i/\chi(B_i)<x_i\) inductively for \(i=1,\ldots,m\), making the
feasible set compact. If a maximizer has some \(B_i=0\), deleting candidate \(i\)
merges \(g_{i-1}\) and \(g_i\); subadditivity of \(\phi\) gives
\(\phi(a+g_{i-1}+g_i)\le\phi(a+g_{i-1})+\phi(a+g_i)\) (with \(\Lambda\) in place
of the second \(a\) when \(i=m\)), so the induction hypothesis applies.

Suppose now that a maximizer lies in the open orthant \(B_1,\ldots,B_m>0\). We
 call a nonempty subset \(T\) \emph{tight} if \(C_\Lambda(T)=W\). At least one
nonempty tight set exists, since otherwise every \(B_i\) could be increased
slightly. Inserting a candidate \(B\) into a gap with left mass \(\ell\) and
right terminal mass \(y\ge a\) multiplies \(C_\Lambda\) by
\begin{equation}
  \frac{\chi(B)(a+\ell)y}{B(\ell+B+y)},
  \label{nn:aux-insertion}
\end{equation}
which is strictly increasing in both \(\ell\) and \(y\). Enlarging a background
selection \(A\) can only reduce the adjacent masses \(\ell\) and \(y\) seen by
newly inserted elements, which yields the submodular inequality
\(C_\Lambda(A\cup B)C_\Lambda(A\cap B)\le C_\Lambda(A)C_\Lambda(B)\), with strict
inequality whenever \(A\) and \(B\) are nonempty and disjoint. Consequently, the
family of nonempty tight sets is closed under union and intersection, so there is
a unique inclusion-minimal nonempty tight set \(T_*\), contained in every
nonempty tight set.

We claim that \(|T_*|=1\). Write \(L(B)=E(B)/B=1/B-(\log\chi)'(B)\). If \(T_*\)
contained two unequal sizes \(u<v\), perturbing \((u,v)\mapsto(u-t,v+qt)\)
changes every nonempty tight cost \(C_\Lambda(T)\) at rate
\(W[L(u)-qL(v)]\) and the empty-set cost \(W\) at rate \(q-1\). Thus every
tight difference \(C_\Lambda(T)-W\) increases to first order if
\(q<A_*:=(L(u)+1/W)/(L(v)+1/W)\), while the objective increases at rate
\((q-1)\phi'(W)-\psi'(u)+q\psi'(v)>0\) if
\(q>D_*:=(\phi'(W)+\psi'(u))/(\phi'(W)+\psi'(v))\). Using \(E(u)\ge E(v)\ge1\),
\(W>u+v\), and \(-z\psi''/\psi'\le1-r<1/2\), we have
\[
  A_*\ge\frac{v(W+u)}{u(W+v)}
     >\sqrt{\frac vu}
     >\left(\frac vu\right)^{1-r}
     \ge\frac{\psi'(u)}{\psi'(v)}\ge D_*,
\]
so any \(q\in(D_*,A_*)\) contradicts maximality. If instead \(T_*\) contained two
equal sizes \(b\), perturbing them by \((b-t,b+t+t^2/(2b))\) increases every
tight cost minus \(W\) by at least \((W-b)t^2/(2b^2)+o(t^2)\) (since
\(L'\le-L/B\)), while the second-order change in the objective has positive
coefficient \(\phi'(W)/(2b)+\psi'(b)/(2b)+\psi''(b)>0\) by \(r>1/2\), again
contradicting maximality.

Thus \(T_*=\{i\}\) is a tight singleton. Splitting the sequence at \(i\) gives
left and right subproblems with empty-set costs \(x,y\ge a\) satisfying
\(W=x+y+B_i-a\) and \(WB_i=\chi(B_i)xy\), and the empty set minimizes both
subproblems (otherwise \(C_\Lambda(\{i\})\) could be reduced below \(W\)).
Applying \eqref{nn:scalar-relation} and the induction hypothesis to the two
subproblems proves \eqref{nn:weighted-bound}.
\end{proof}

We now pass from \(\chi_\theta\) to the actual block kernel \(e^\theta K_b(S)\)
using the mass-shift change of variables~\cite[Lemmas~3.6 and 3.8]{yl-silver}.

\begin{proposition}[Checkpoint selection with fixed gaps]
\label{nn:fixed-gap}
Fix \(C_3\) as in Lemma~\ref{nn:properties} and \(a\ge3B_*\) as in
Lemma~\ref{nn:scalar}. For every \(\theta\in[0,\log4]\), \(m\ge0\),
\(g_0,\ldots,g_m\ge0\), and \(\lambda\ge a\), define
\[
  \Psi^\theta_\lambda(T)
  =\bigl(\lambda+s_{\rm tail}(T)\bigr)
   \prod_{i\in T}e^\theta K_{b_i}\bigl(s_i(T)\bigr),
\]
where only candidates with \(b_i\ge B_*\) may be selected in \(T\). If
\(V_\lambda\) denotes the supremum of \(\min_T\Psi^\theta_\lambda(T)\) over all
\(b_1,\ldots,b_m\ge0\), then
\begin{equation}
  \phi_\theta(V_\lambda)
  \le\sum_{j=0}^{m-1}\phi_\theta(a+g_j)+\phi_\theta(\lambda+g_m).
  \label{nn:fixed-gap-bound}
\end{equation}
\end{proposition}

\begin{proof}
We induct on \(m\) simultaneously over all \(g_0,\ldots,g_m\ge0\) and
\(\lambda\ge a\). For an eligible candidate \(b\ge B_*\), the insertion ratio is
\begin{equation}
  \frac{e^\theta c(b)\bigl(a+\ell+\Delta(b)\bigr)y}{b(\ell+b+y)},
  \qquad y\ge a,
  \label{nn:original-insertion}
\end{equation}
which strictly increases in \(\ell\) and \(y\) because
\(b+y-a-\Delta(b)>0\). Moreover, if inserting a checkpoint changes the next
selected checkpoint to \(b_{\rm new}\), the new effective right offset is
\(a+\Delta(b_{\rm new})\), whereas the previous right mass included the full
\(b_{\rm new}>\Delta(b_{\rm new})\); hence \(\Psi^\theta_\lambda\) enjoys the
same strict submodularity of tight sets as in Lemma~\ref{nn:weighted}.

Any candidate with \(b\le a/2\) has insertion ratio at least
\(a^2/[b(a+b)]\ge4/3>1\) and therefore never belongs to a minimizing set, and any
candidate with \(b\le a\) can be deleted and merged into its neighboring gaps by
subadditivity of \(\phi_\theta\) and the induction hypothesis. On the remaining
region \(b_1,\ldots,b_m>a/2\), \(\min_T\Psi^\theta_\lambda(T)\to0\) whenever
\(\max_i b_i\to\infty\) (by selecting the first divergent candidate and applying
the induction hypothesis to its suffix), so any violation of
\eqref{nn:fixed-gap-bound} would attain an interior maximum with all
\(b_i>a/2\).

At such an interior maximizer, both \(\varnothing\) and at least one nonempty
subset \(T\) must attain the minimum \(W=\min\Psi^\theta_\lambda\) (if only
\(\varnothing\) were minimal, increasing a \(b_i\) would increase \(W\); if all
minimizers were nonempty, decreasing an element in their intersection would
increase \(W\) since \(K_b(S)\) decreases in \(b\)). Fix a nonempty tight set
\(T\). For each \(i\in T\), shift \(\Delta_i=\Delta(b_i)\) into its preceding gap
and set \(B_i=b_i-\Delta_i\). This leaves all skipped masses unchanged and
rewrites the factor at \(i\in T\) as
\[
  \frac{e^\theta\bigl(c(b_i)-e(b_i)\bigr)}{B_i}(a+s_i+\Delta_i)
  \le\frac{\chi_\theta(B_i)}{B_i}(a+s_i+\Delta_i)
\]
by \eqref{nn:inflation}. Treating the unselected indices outside \(T\) as part of
the fixed gaps and applying Lemma~\ref{nn:weighted} gives
\[
  \phi_\theta(W)+\sum_{i\in T}\psi_\theta(B_i)
  \le\sum_{i\in T}\phi_\theta(a+\Delta_i+u_i)+\phi_\theta(\lambda+u_{\rm tail}),
\]
where \(u_i\) and \(u_{\rm tail}\) are the total masses of the intervals between
consecutive elements of \(T\). Because \(T\) is tight for
\(\Psi^\theta_\lambda\), the empty selection is optimal on each sub-interval
between elements of \(T\) with terminal weight \(a+\Delta_i\) (and \(\lambda\) on
the final interval). Applying the induction hypothesis to each sub-interval and
bounding the shift increments by
\[
  \phi_\theta(a+g+\Delta_i)-\phi_\theta(a+g)\le\phi_\theta(\Delta_i)\le\psi_\theta(B_i)
\]
via subadditivity and \eqref{nn:charge} cancels \(\sum_{i\in T}\psi_\theta(B_i)\)
and yields \eqref{nn:fixed-gap-bound}.
\end{proof}

\begin{lemma}[Inverse potential and prefix amplification]
\label{nn:inverse}
For \(k\ge1\) and \(\theta\in[0,\log4]\), define
\begin{equation}
  \lambda_{k,\theta}
  =\phi_\theta^{-1}\bigl((k+1)\phi_\theta(a+1)\bigr).
  \label{nn:lambda}
\end{equation}
Then \(a k^{p_\theta}\le\lambda_{k,\theta}\le(a+1)(k+1)^2\), and as
\(k\to\infty\), uniformly in \(\theta\in[0,\log4]\),
\[
  \log\lambda_{k,\theta}
  =p_\theta\log k+\kappa_\theta\log\log k+O(1),
  \qquad
  \bigl|\partial_\theta\log\lambda_{k,\theta}\bigr|=O(\log k).
\]
Furthermore, if a sequence has at most \(k\) candidates and its fixed gaps have
total sum at most \(27k/64\), then every candidate prefix satisfies
\begin{equation}
  \min_T\Psi^\theta_\mu(T)
  \le4\max(\lambda_{k,\theta},\mu)
  \qquad\text{for all }\mu\ge a.
  \label{nn:prefix-budget}
\end{equation}
\end{lemma}

\begin{proof}
Since \(z\phi_\theta'(z)/\phi_\theta(z)>1/2\) and \(\phi_\theta(z)/z^{1/p_\theta}\)
is decreasing, we have \(\phi_\theta(4t)\ge2\phi_\theta(t)\) and
\(ak^{p_\theta}\le(a+1)(k+1)^{p_\theta}\le\lambda_{k,\theta}\le(a+1)(k+1)^2\).
Taking logarithms in \eqref{nn:lambda} and differentiating implicitly with
respect to \(\theta\) yield the asymptotic expansion and derivative bound.

For \eqref{nn:prefix-budget}, pad the fixed gaps with zeros to count \(k+1\). By
concavity of \(\phi_\theta\),
\(\sum_{j=0}^k\phi_\theta(a+g_j)\le(k+1)\phi_\theta(a+1)=\phi_\theta(\lambda_{k,\theta})\).
Applying Proposition~\ref{nn:fixed-gap} to any prefix with terminal weight
\(\mu\ge a\) bounds \(\phi_\theta(\min_T\Psi^\theta_\mu(T))\) by
\(\phi_\theta(\lambda_{k,\theta})+\phi_\theta(\mu)\le2\phi_\theta(\max(\lambda_{k,\theta},\mu))\le\phi_\theta(4\max(\lambda_{k,\theta},\mu))\).
\end{proof}

\subsection{Finite checkpoint insertion and proof of Theorem~\ref{nn:joint}}

For \(C>E\ge0\) with \(E<1\), let \(x>e\) be the unique root of
\(x(\log x-1)=C-E\) and set \(u(C,E)=2C/x\). By concavity of the logarithm, the
tangent line at \(Cz+E=x\) gives
\begin{equation}
  2\log(Cz+E)\le u(C,E)(1+z)
  \qquad(z\ge0).
  \label{nn:affine-tangent}
\end{equation}
For \(H>64a\), set
\begin{equation}
  C_H=e^\theta c(H)\frac{H-a}{H},
  \qquad
  E_H=e^\theta e(H),
  \qquad
  u_H=u(C_H,E_H)>\frac12.
  \label{nn:insertion-coefficient}
\end{equation}

\begin{theorem}[Finite checkpoint insertion for nonnegative schedules]
\label{nn:finite}
Let \(0\le\theta\le\log4\), \(N\ge k\ge2\), \(t=\log k\), \(p=p_\theta\),
\(\lambda=\lambda_{k,\theta}\), and \(K=2N+1\). Suppose an integer \(M\ge1\) and
a threshold \(H\) satisfy
\[
  H\ge k^2,\qquad
  H>64a,\qquad
  M\log\left(1+\frac{H}{k^2}\right)\ge1+\frac{2-p}{2}t.
\]
If \(d\ge M+1\) and
\begin{equation}
  2\theta(d-1)\ge\log\frac{\lambda}{a^2}+\log H+u_H\frac{MH}{H-a},
  \label{nn:finite-condition}
\end{equation}
then
\begin{equation}
  V^+_{N,d}\ge\frac{k^2}{128\lambda(2N+1)^2}.
  \label{nn:finite-bound}
\end{equation}
\end{theorem}

\begin{proof}
Suppose that a nonnegative schedule \(h\) has worst-case gap
\(w=W_{N,d}(h)<k^2/(128\lambda K^2)\), and set \(s_j=(k^2/K^2)h_j\). By
Lemma~\ref{lem:cutoff}, at most \(k\) candidates have complementary tail sum at
most \(27k/64\). By Lemma~\ref{lem:spectral} at \(y=1/K\) and
\(\lambda\ge ak^p\),
\[
  \sum_{j=1}^N\log\left(1+\frac{s_j}{k^2}\right)
  \le1+\log(K\sqrt{2w})
  <1+\frac{2-p}{2}t.
\]
Let \(\mathcal E=\{j:s_j>H\}\) be the set of exceptional steps, with
\(m=|\mathcal E|\), and let \(R=\sum_{j\notin\mathcal E}s_j\) be the total
ordinary mass. Since \(\log(1+x/k^2)\ge\frac{\min(x,H)}{H}\log(1+H/k^2)\) for all
\(x\ge0\) by concavity on \([0,H]\), the hypothesis on \(M\) implies
\begin{equation}
  R+mH\le MH,
  \qquad m\le M\le d-1.
  \label{nn:coupled-mass}
\end{equation}
Every step in \(\mathcal E\) exceeds \(H\ge k^2>27k/64\) and therefore belongs
to the \(k\) largest candidates.

Let \(I\) be a minimizing checkpoint selection for \(\Psi^\theta_\lambda\), so
\(\Psi^\theta_\lambda(I)\le4\lambda\) by Lemma~\ref{nn:inverse}. Write
\(A(I)=\prod_{i\in I}K_{b_i}(s_i)^{-1}\) and \(T\) for its final gap. Since
\(\Psi^\theta_\lambda(I)=e^{\theta|I|}(\lambda+T)/A(I)\) and
\((\lambda+T)^2\ge4(\lambda-1)(1+T)\), Lemma~\ref{nn:realization} and step
rescaling \eqref{eq:scale} yield an instance in \(\R^{|I|+1}\) with gap at least
\((k^2/K^2)/(32\lambda)>w\) whenever \(|I|\le d-1\).

Hence \(|I|\ge d\). Let \(I_r\) denote the first \(r\) checkpoints of \(I\), and
choose the largest \(r\) such that \(P=I_r\) satisfies
\(|P\cup\mathcal E|\le d-1\). Since \(|I_r\cup\mathcal E|\) starts at \(m\le d-1\),
increases by at most \(1\) per step, and ends at least \(d\), this prefix \(P\)
satisfies
\begin{equation}
  r+j=d-1,
  \qquad
  r=|P|,\quad j=|\mathcal E\setminus P|.
  \label{nn:actual-count}
\end{equation}
Let \(b_{\rm next}\) be the \((r+1)\)st checkpoint of \(I\) and set
\(\mu=a+\Delta(b_{\rm next})\). Because \(I\) is minimal, \(P\) is optimal on the
candidate prefix preceding \(b_{\rm next}\) with terminal weight \(\mu\), so
\eqref{nn:prefix-budget} gives
\begin{equation}
  A(P)\ge\frac{e^{\theta r}}{4}\frac{\mu}{\max(\lambda,\mu)}
      \ge\frac{e^{\theta r}a}{4\lambda}.
  \label{nn:prefix-amplification}
\end{equation}

Now insert the \(j\) missing exceptional steps \(\mathcal E\setminus P\) into
\(P\). Their preceding unselected gap masses \(v_i\) consist only of ordinary
steps and are pairwise disjoint and disjoint from the final ordinary tail \(T\),
so
\begin{equation}
  \sum_{i=1}^j v_i+T\le R.
  \label{nn:disjoint-tail}
\end{equation}
Inserting checkpoints only decreases the gap masses seen by the already selected
checkpoints in \(P\). For each inserted exceptional step \(b_i>H\), monotonicity
of \(c,e\) and \eqref{nn:affine-tangent} give
\[
  2\theta j+2\sum_{i=1}^j\log K_{b_i}(v_i)
  \le u_H\frac{jH+\sum_{i=1}^j v_i}{H-a}
  \le u_H\frac{MH-T}{H-a},
\]
and \((1+T)e^{-u_HT/(H-a)}\le1+(H-a)/(eu_H)\le H\). By Lemma~\ref{nn:realization},
the combined selection \(P\cup\mathcal E\) of size \(d-1\) realizes in \(\R^d\)
the objective value
\[
  \frac1{4(1+T)}A(P\cup\mathcal E)^2
  \ge\frac{e^{2\theta(d-1)}a^2}{64\lambda^2H\exp\{u_HMH/(H-a)\}}
  \ge\frac1{64\lambda}
\]
by \eqref{nn:finite-condition}, contradicting \(w<k^2/(128\lambda K^2)\) after
rescaling by \eqref{eq:scale}.
\end{proof}

Let \(W(z)\) denote the principal Lambert function \(W(z)e^{W(z)}=z\), and set
\begin{equation}
  u_\theta=2W(e^{\theta-1}),
  \qquad
  \eta_\theta=\sqrt{2(2-p_\theta)u_\theta}.
  \label{nn:shortening}
\end{equation}

\begin{corollary}[Asymptotic insertion condition]
\label{nn:shortening-cor}
There exist absolute constants \(t_0,C>0\) such that, uniformly for
\(\theta\in[0,\log4]\), the lower bound \eqref{nn:finite-bound} holds whenever
\(N\ge k\), \(t=\log k\ge t_0\), \(d\ge M+1\) with
\(M=\bigl\lceil\sqrt{(1+(2-p_\theta)t/2)/u_\theta}\bigr\rceil\), and
\begin{equation}
  2\theta(d-1)\ge(p_\theta+2)t+\kappa_\theta\log t+\eta_\theta\sqrt t+C.
  \label{nn:asymptotic-condition}
\end{equation}
\end{corollary}

\begin{proof}
Set \(B_t=1+(2-p_\theta)t/2\) and \(H=k^2\exp(B_t/M)\). For \(t\ge t_0\) large,
\(M\log(1+H/k^2)>B_t\) and \(H>64a\). Since \(c(H)=1+O(1/\log H)\) and
\(e(H)=O((\log H)^{-4})\), smooth dependence of \(u(C,E)\) near \((e^\theta,0)\)
gives \(u_HH/(H-a)=u_\theta+O(1/\log H)\) uniformly in \(\theta\). Because
\(M=\Theta(\sqrt t)\), we have
\[
  \frac{B_t}{M}+u_H\frac{MH}{H-a}
  \le2\sqrt{B_tu_\theta}+u_\theta+O(t^{-1/2})
  =\eta_\theta\sqrt t+O(1).
\]
Substituting this and the expansion of \(\log\lambda_{k,\theta}\) from
Lemma~\ref{nn:inverse} into \eqref{nn:finite-condition} yields
\eqref{nn:asymptotic-condition}.
\end{proof}

\begin{proof}[Proof of Theorem~\ref{nn:joint}]
For the unrestricted bound \eqref{nn:full-dimension}, take \(\theta=0\), all
\(N\) steps as candidates with zero fixed gaps, and \(\lambda\) defined by
\(\phi_0(\lambda)=N\phi_0(a)\). Proposition~\ref{nn:fixed-gap} gives a selection
\(I\subseteq\{1,\ldots,N\}\) with \(\Psi^0_\lambda(I)\le4\lambda\), which
realizes objective value at least \(1/(32\lambda)\) in dimension
\(|I|+1\le N+1\). Inverting \(\phi_0\) gives
\(\lambda\asymp N^s[\log(N+2)]^{\kappa_0}\), proving \eqref{nn:full-dimension}.

For the joint bound \eqref{nn:joint-bound}, set \(k=N\) and \(L=\log N\) in
Corollary~\ref{nn:shortening-cor}. For \(C_d\) and \(N_0\) sufficiently large and
\(d\ge C_dL\), the equation
\begin{equation}
  2\theta(d-1)=(p_\theta+2)L+\kappa_\theta\log L+\eta_\theta\sqrt L+C
  \label{nn:theta-equation}
\end{equation}
has a unique solution \(\theta\in(0,\log4]\) satisfying \(\theta=O(L/d)\) and
\(d\ge M+1\). Differentiating \(p_\theta=\log_2(1+\sqrt{1+e^\theta})\) at
\(\theta=0\) gives
\[
  p_\theta'=\frac{1-(1+e^\theta)^{-1/2}}{2\log2},
  \qquad
  p_\theta=s+\frac\theta D+O(\theta^2).
\]
Write \(X=L^2/d\). Expanding \eqref{nn:theta-equation} around \(\theta=0\) yields
\[
  \theta L=\frac{s+2}{2}X+O\left(\frac{X}{\sqrt L}+\frac{X^2}{L}\right),
\]
where \(X\log L/L\) is absorbed into \(X/\sqrt L\). Substituting this into
Lemma~\ref{nn:inverse} gives
\[
  \log\lambda_{N,\theta}
  =sL+\kappa_0\log L+a_+X+O\left(1+\frac{X}{\sqrt L}+\frac{X^2}{L}\right).
\]
Using \(X/\sqrt L\le1+X^2/L\) and \((2N+1)^2\le9N^2\) in \eqref{nn:finite-bound}
completes the proof of \eqref{nn:joint-bound}.
\end{proof}

\subsection{Logarithmic and sublogarithmic dimension regimes}

For \(0<\theta\le\log4\), define
\[
  \beta_\theta=2-p_\theta,
  \qquad
  b_\theta=\frac{2\theta}{p_\theta+2},
  \qquad
  g_\theta=\beta_\theta b_\theta.
\]

\begin{theorem}[Exponent curve for logarithmic and sublogarithmic dimensions]
\label{nn:curve}
There is a unique \(\theta_*\in(0,\log4)\) solving
\begin{equation}
  4-p_{\theta_*}^2=4\theta_*p_{\theta_*}'.
  \label{nn:optimizer}
\end{equation}
Write \(g_*=g_{\theta_*}\approx0.2546088726\) and \(c_*=1/b_{\theta_*}\), and
define
\[
  E_+(c)=
  \begin{cases}
    2-g_*c, & 0<c\le c_*,\\
    p_{\theta_c}, & c\ge c_*,
  \end{cases}
  \qquad
  \text{where }2c\theta_c=p_{\theta_c}+2\quad(0<\theta_c\le\theta_*).
\]
If \(d_N/\log N\to c\in(0,\infty)\), then
\(V^+_{N,d_N}\ge N^{-E_+(c)-o(1)}\). For \(d=\lceil c\log N\rceil\),
\[
  V^+_{N,d}\ge N^{-E_+(c)}\exp\bigl\{-O_c(\sqrt{\log N})\bigr\}.
\]
Furthermore, for every fixed \(\theta\in(0,\log4]\), as \(d\to\infty\) with
\(d=o(\log N)\),
\begin{equation}
  \log(N^2V^+_{N,d})\ge
  g_\theta d-q_\theta\sqrt d
  -\frac{4\kappa_\theta}{p_\theta+2}\log d-O_\theta(1),
  \qquad
  q_\theta=\frac{2\beta_\theta\sqrt{\beta_\theta\theta u_\theta}}{(p_\theta+2)^{3/2}}.
  \label{nn:sublog}
\end{equation}
\end{theorem}

\begin{proof}
Fix \(\theta\in(0,\log4]\) and set \(u=\min(\log N,b_\theta d)\). Choosing
\(k=\lfloor\exp(u-C_\theta\sqrt u)\rfloor\) with \(C_\theta>0\) sufficiently
large satisfies \eqref{nn:asymptotic-condition} and gives
\begin{equation}
  \log(N^2V^+_{N,d})\ge\beta_\theta\min(\log N,b_\theta d)-O_\theta(\sqrt u).
  \label{nn:fixed-penalty}
\end{equation}
The derivative \(g_\theta'\) has the sign of
\(F(\theta)=4-p_\theta^2-4\theta p_\theta'\), which is strictly decreasing on
\([0,\log4]\) (since \(p_\theta'>0\) and \(p_\theta''>0\)) with \(F(0)>0\) and
\(F(\log4)<0\). Thus \(\theta_*\) in \eqref{nn:optimizer} is the unique
maximizer of \(g_\theta\). Since \(b_\theta\) is strictly increasing and
\(\beta_\theta\) is strictly decreasing, maximizing \eqref{nn:fixed-penalty}
over \(\theta\) chooses \(\theta=\theta_*\) when \(c\le c_*\) and the saturation
root \(\theta=\theta_c\) when \(c>c_*\).

Finally, when \(d\to\infty\) with \(d=o(\log N)\), choosing \(k\) in
Corollary~\ref{nn:shortening-cor} with
\[
  \log k=b_\theta d-\frac{\eta_\theta\sqrt{b_\theta}}{p_\theta+2}\sqrt d
         -\frac{\kappa_\theta}{p_\theta+2}\log d-O_\theta(1)
\]
satisfies \eqref{nn:asymptotic-condition} and substitutes into
\(\log(N^2V^+_{N,d})\ge\beta_\theta\log k-\kappa_\theta\log\log k-O_\theta(1)\)
to give \eqref{nn:sublog}.
\end{proof}
