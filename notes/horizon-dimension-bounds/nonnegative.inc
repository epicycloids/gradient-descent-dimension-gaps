\section{Nonnegative schedules}\label{nn:section}

We adapt the backward-trajectory and adjacent-coordinate construction of
Ye--Liu~\cite[Lemmas~2.2, 3.1, and 3.2; Appendix~A]{yl-silver}, which
develops the checkpoint constructions of Ma--Chen~\cite[Theorem~4.1]{mc}
and Jung--Cho--Yun~\cite[Section~2]{jcy}. We use an arcsine profile with
explicit turning cost and allow its parameters to vary between checkpoints.
A selection of $q$ steps, called checkpoints, gives a lower-bound
instance in $q+1$ coordinates. The unselected steps between consecutive
checkpoints form a gap; its mass is their sum. The local construction
and the selection estimate below prove the following bound, with
$s,D,\kappa_0,a_+$ as defined in Section~1.
\begin{theorem}\label{nn:joint}
There are positive constants $c,C,C_d,N_0$ such that, for
$N\ge N_0$ and $d\ge C_d\log N$, writing $L=\log N$,
\begin{equation}\label{nn:joint-bound}
 V^+_{N,d}\ge cN^{-s}L^{-\kappa_0}
 \exp\left\{-a_+\frac{L^2}{d}-C\frac{L^3}{d^2}\right\}.
\end{equation}
Also, for all $N\ge1$,
\begin{equation}\label{nn:full-dimension}
 V^+_{N,N+1}\ge cN^{-s}[\log(N+2)]^{-\kappa_0}.
\end{equation}
\end{theorem}
\subsection{A local arc and its smooth convex realization}

\begin{lemma}[Discrete turning]\label{nn:turning}
Let $P$ be a positive smooth function on $[0,1]$, with
$P(1)=\epsilon>0$. Put
\[
 v(q)=(P(q),-q),\qquad M(q)=-P'(q),\qquad
 \omega(q)=P(q)M(q)-q.
\]
Suppose $M>0$, $\omega>0$, and $\omega'\ge0$.
For every finite list of nonnegative steps there is a backward
trajectory ending at $v(1)$ whose gradient at each point is its
projection onto $\operatorname{conv}(0,v([0,1]))$.
The parameters $q$ decrease along the backward trajectory.
If $H_{\rm turn}$ is the sum of steps whose projected point has $q>0$,
then
\begin{equation}\label{nn:turning-bound}
 \log(1+H_{\rm turn})
 \le I:=\int_0^1\frac{1+\omega'(q)+M(q)^2}{\omega(q)}\,dq.
\end{equation}
\end{lemma}
\begin{proof}
The identity $PM'=1+M^2+\omega'$ implies $M'>0$ and $P''<0$.
The vector $n(q)=(1,-M(q))$ supports the gradient body at $v(q)$:
the assertion against other arc points is the tangent inequality
for $P$, and its support gap against zero is $P(q)+qM(q)>0$.

Suppose the current backward point is
$r=v(Q)+\tau_Qn(Q)=(u,-y)$, where $Q>0$ and $\tau_Q\ge0$.
For $0\le q\le Q$, define
\[
 h(q)=\frac{(Q-q)+(P(q)-P(Q))M(q)+
                    \tau_Q(M(Q)-M(q))}{\omega(q)}.
\]
This continuous nonnegative function has $h(Q)=0$.
For a prescribed step $0\le h<h(0)$, choose a root $h(q)=h$.
The identity
$h\omega(q)=y-uM(q)+\omega(q)$ gives
$r+h v(q)-v(q)=\tau_{\rm new}n(q)$, where
\[
 \tau_{\rm new}=u+(h-1)P(q)\ge\tau_Q.
\]
Indeed, $h\omega(q)\ge(P(q)-P(Q))M(q)$ and
$\omega(q)\le P(q)M(q)$ imply
$hP(q)\ge P(q)-P(Q)$. Thus the required projection is valid.
If $h\ge h(0)$, use $q=0$. The inequality is then
$y\le M(0)[u+(h-1)P(0)]$; the residual is a nonnegative
combination of $(1,-M(0))$ and $(1,0)$.
Once $q=0$ is reached, all earlier steps use this endpoint.
Starting at $(\epsilon,-1)$, the backward coordinates satisfy
$u\ge\epsilon$, $y\ge1$, and $y/u\le1/\epsilon$.

At a curved step, the projection equation yields
\[
 h\omega(q)=u[M(Q)-M(q)]-\omega(Q)+\omega(q),
 \qquad
 \frac{u_{\rm new}}u
 \le1+\frac{P(q)}{\omega(q)}[M(Q)-M(q)].
\]
Regarding $P,\omega$ as functions of $m=M(q)$, choose a positive
function $B$ with $B'/B=P/\omega$. Direct differentiation gives
\[
 \frac{B''}{B}
 =\frac{P^2M'-M\omega-P\omega'}{\omega^2M'}
 =\frac{P+qM}{\omega^2M'}>0.
\]
The tangent inequality for $B$ bounds the preceding ratio by
$B(M(Q))/B(M(q))$. These ratios telescope over all curved steps.
Their first-coordinate increase is at least
$\epsilon H_{\rm turn}$, so
\[
 1+H_{\rm turn}\le\frac{B(M(1))}{B(M(0))},\qquad
 \log\frac{B(M(1))}{B(M(0))}
 =\int_0^1\frac{PM'}{\omega}\,dq=I.
\]
\end{proof}

\begin{lemma}[Arcsine transfer]\label{nn:arc}
For $0<\epsilon,\gamma\le1/2$, put
\[
 c_{\rm arc}=\sqrt{1+2\gamma+\epsilon^2},\qquad
 a_{\rm arc}
 =8\exp\left\{\frac{\pi^2(1+\epsilon^2)}{4\gamma}+1\right\}
       \epsilon^{-4}.
\]
For any nonnegative gap of total mass $S$, a following step
$\beta\ge1+\epsilon^{-2}$, and
$C_{\rm off}\ge c_{\rm arc}a_{\rm arc}/2$, there is a nonnegative
convex $1$-smooth function on $\R^2$ whose trajectory from $(1,0)$
ends at $(U,Y+G)$, where
\[
 G=\frac{\beta}{c_{\rm arc}S+\epsilon\beta+C_{\rm off}},
 \qquad U,Y\ge0.
\]
The function is zero on both rectangles
$\{z_1\le0,z_2\ge0\}$ and $\{z_1\le U,z_2\ge Y\}$.
During the gap the first coordinate decreases and remains at least
$U$, while the second increases from zero to $Y$.
\end{lemma}
\begin{proof}
Write $C=1+\epsilon^2$, $A_\epsilon=\arcsin(C^{-1/2})$, and use
\[
 \omega(q)=\frac{\gamma}{A_\epsilon\sqrt{C-q^2}},\qquad
 P(q)^2=C-q^2+\frac{2\gamma}{A_\epsilon}
       \left[A_\epsilon-\arcsin(q/\sqrt C)\right].
\]
Then $P(1)=\epsilon$, $P(0)=c_{\rm arc}$,
$-PP'=q+\omega$, $\omega'\ge0$, and $\int_0^1\omega=\gamma$.
The hypotheses of Lemma~\ref{nn:turning} hold. Since
$M=(q+\omega)/P$ and $P^2\ge C-q^2$,
\[
 \int_0^1\left(\frac1\omega+\frac{q^2}{\omega P^2}\right)dq
 \le\frac{C A_\epsilon^2}{\gamma},
 \quad
 \int_0^1\frac{\omega'}{\omega}\,dq=\log\frac{\sqrt C}{\epsilon},
 \quad
 \int_0^1\frac{2q+\omega}{P^2}\,dq
 \le\log\frac{c_{\rm arc}^2}{\epsilon^2}.
\]
Here $c_{\rm arc}^2\sqrt C\le9\sqrt5/8<e$. Consequently
\[
 I<\frac{\pi^2(1+\epsilon^2)}{4\gamma}
        +1+3\log(1/\epsilon).
\]

Apply the backward construction to the gap. If its projected
gradients are $v(q_j)$, write
$P_{\rm sum}=\sum h_jP(q_j)$ and $Q_{\rm sum}=\sum h_jq_j$.
Then $P_{\rm sum}\le c_{\rm arc}S$ and
$Q_{\rm sum}\le H_{\rm turn}$. Set
\[
 \rho=(c_{\rm arc}S+\epsilon\beta+C_{\rm off})^{-1},
 \quad
 r_0=(\epsilon+P_{\rm sum},-1-Q_{\rm sum}),\quad
 z_\circ=(1,0)-\rho r_0.
\]
Let $\mathcal K$ be the convex hull of zero and the finitely many
gradients used, including $v(1)$, and define
\[
 f(z)=\max_{g\in\rho\mathcal K}
       \left\{\langle g,z-z_\circ\rangle-\frac12\norm g^2\right\}.
\]
This is the Moreau envelope of the translated support function.
Its maximizing vector is $\Pi_{\rho\mathcal K}(z-z_\circ)$.
The projection variational inequalities imply
$\norm{\Pi x-\Pi y}^2\le\langle\Pi x-\Pi y,x-y\rangle$;
thus $f$ is convex and $1$-smooth. The backward projection equations
give exactly its prescribed gradient-descent trajectory.

Put $C_{\rm req}=\epsilon+(1+H_{\rm turn})/\epsilon$.
The bound on $I$ shows
$c_{\rm arc}a_{\rm arc}/2\ge C_{\rm req}$.
For every retained gradient,
\[
 \langle v(q),z_\circ\rangle
 \ge\rho P(q)\left[
 C_{\rm off}-\epsilon-\frac{1+H_{\rm turn}}{\epsilon}\right]\ge0.
\]
Since its components have signs $(+,-)$, every supporting affine
form is nonpositive on the first stated rectangle; there $f=0$.
Immediately before the checkpoint the point is
$(1-\rho P_{\rm sum},\rho Q_{\rm sum})$. After it, set
\[
 U=1-\rho(P_{\rm sum}+\epsilon\beta)\ge0,\qquad
 Y=\rho Q_{\rm sum},\qquad G=\rho\beta.
\]
For every retained gradient,
\[
 \langle v(q),(U,Y)-z_\circ\rangle
 =\rho[(1-\beta)\epsilon P(q)+q]\le0,
\]
because $q/P(q)\le1/\epsilon$.
This gives the second zero rectangle. The coordinate monotonicity
follows from the signs of the gradients.
\end{proof}

Fix $C_0=\pi^2/4$ and $B_*=\exp(4096)$. For $b\ge B_*$, define
\begin{equation}\label{nn:kernel}
 c(b)=1+\frac{C_0}{\log b}
             +\frac{24C_0\log\log b}{(\log b)^2},
 \qquad e(b)=\frac2{(\log b)^4},\qquad
 K_b(S)=\frac{c(b)(a+S)}b+e(b).
\end{equation}
The fixed offset $a$ will be chosen below.

\begin{lemma}[Kernel and coordinate count]\label{nn:realization}
For every $a\ge1$, every nonnegative schedule, and every selection
of $q$ steps $b_i\ge B_*$, let $S_i$ be the intervening gap masses
and $T$ the final gap. There is an admissible function on $\R^{q+1}$
with initial point $e_1$, minimizer zero, and terminal value
\begin{equation}\label{nn:objective}
 \frac1{4(1+T)}\prod_{i=1}^q K_{b_i}(S_i)^{-2}.
\end{equation}
For $q=0$ the empty product is one.
The coefficient functions $c,e$ decrease, $c\le5/4$, and, writing
$\Delta(b)=e(b)b/c(b)$ and $B(b)=b-\Delta(b)$,
\begin{equation}\label{nn:moved-mass}
 0<\Delta(b)<b/50,\qquad
 \Delta(b)\le\frac{3B(b)}{[\log B(b)]^4}.
\end{equation}
\end{lemma}
\begin{proof}
For $t=\log b\ge4096$, use
$\epsilon=t^{-4}$ and $\gamma=C_0/(t-22\log t)$ in
Lemma~\ref{nn:arc}. Since $22\log t/t<1/20$,
\[
 a_{\rm arc}
 =8e\,\frac b{t^6}\exp\{(t-22\log t)t^{-8}\}
 <24b/t^6.
\]
Also
\[
 c(b)-1-\gamma-\epsilon^2/2
 =\frac{C_0\log t}{t^2}
   \left(24-\frac{22}{1-22\log t/t}\right)-\frac1{2t^8}>0.
\]
Hence $c_{\rm arc}\le c(b)\le5/4$ and
$c_{\rm arc}a_{\rm arc}+\epsilon b\le2b/t^4=e(b)b$.
The condition $b\ge2(1+t^8)$ holds at $t=4096$ and persists,
since $e^t/(1+t^8)$ increases for $t\ge8$.
The estimates on $\Delta$ follow from
$\Delta(b)/b\le2/t^4$ and $B(b)\ge49b/50$.
The formulas directly give decreasing $c,e$.

Apply the local construction using half the original steps:
$S=S_i/2$, $\beta=b_i/2$, and
\[
 C_{{\rm off},i}
 =\frac12[c(b_i)(a+S_i)+e(b_i)b_i
                     -c_{{\rm arc},i}S_i-\epsilon_i b_i].
\]
This is at least $c_{{\rm arc},i}a_{{\rm arc},i}/2$.
Its exact transfer is $G_i=K_{b_i}(S_i)^{-1}$.
Let $f_i,U_i,Y_i$ be its local data and define
\[
 A_1=1,\quad \ell_1=0,\quad
 A_{i+1}=A_iG_i,\quad \ell_{i+1}=A_iY_i,
 \quad
 F_i(x)=A_i^2 f_i\left(\frac{x_i-\ell_i}{A_i},
                                  \frac{x_{i+1}}{A_i}\right).
\]
Let $H_\delta$ be zero on $(-\infty,0]$, equal to $z^2/2$
on $[0,\delta]$, and equal to $\delta z-\delta^2/2$ above
$\delta$. With $\delta=A_{q+1}/(1+T)$, set
\[
 F(x)=\frac12\sum_{i=1}^qF_i(x)
       +\frac12H_\delta(x_{q+1}-\ell_{q+1}).
\]
Before a block's checkpoint, its output is at most its activation
offset $\ell_{i+1}$, so the next block lies in its first zero
rectangle. At the checkpoint that next block starts at normalized
input $(1,0)$. During its evolution its first coordinate stays at
least its offset, keeping the preceding block in its second zero
rectangle. Induction shows that precisely the prescribed block is
active. This also proves the assertion when the arcs differ between
blocks.

Each $F_i$ is $1$-smooth on two adjacent coordinates. After its
coefficient $1/2$ is included, the sum of all quadratic upper
remainders, including the Huber term, is at most $\norm v^2/2$:
each coordinate occurs in at most two components. Thus $F$ is
globally $1$-smooth and convex. Every component is nonnegative and
vanishes at zero, since $\ell_i\ge0$.
The initial distance from that minimizer is one.
During the tail the final coordinate above its offset ends at
$A_{q+1}-\delta T/2=\delta(1+T/2)\ge\delta$.
All partial tail sums are at most $T$, so this coordinate stays on
the affine Huber branch. Its final contribution is
$A_{q+1}^2/[4(1+T)]$, proving \eqref{nn:objective}.
The single Huber function gives the case $q=0$.
\end{proof}

\subsection{The critical splitting potential}

For $0\le\theta\le\log4$, define
\[
 \begin{gathered}
 \chi_0=e^\theta,\quad z_0=\sqrt{1+\chi_0},\quad \rho=1+z_0,\quad
 p=p_\theta=\log_2\rho,\quad \nu=1/p,\\
 D_{\chi_0}=2z_0\rho\log2,\qquad
 A=A_\theta=\frac{C_0\chi_0}{D_{\chi_0}p^2},
 \quad \kappa_\theta=p_\theta A_\theta.
 \end{gathered}
\]
Here and below these parameters range over the indicated compact
interval. Fix $H_0=e^{1024}$ and write $\ell(z)=\log(H_0+z)$.
Set
\begin{equation}\label{nn:potential}
 \begin{aligned}
 \phi_\theta(z)&=z^\nu\ell(z)^{-A}
       \exp\left\{\frac{16(\log\ell(z)+1)}{\ell(z)}\right\},
 \\
 \psi_\theta(z)&=C_3\phi_\theta(z)\ell(z)^{-4\nu},
 \qquad \phi_\theta(0)=\psi_\theta(0)=0.
 \end{aligned}
\end{equation}
The positive constant $C_3$ will be fixed before $a$.

Write $\widehat c(t)=1+C_0/t+24C_0\log t/t^2$ and
$\delta_*=-\widehat c'(4096)/\widehat c(4096)>0$.
Extend the coefficient to every $B>0$ by
\begin{equation}\label{nn:chi}
 \chi_\theta(B)=
 \begin{cases}
 e^\theta c(B),&B\ge B_*,\\
 e^\theta c(B_*)(B_*/B)^{\delta_*},&0<B<B_*.
 \end{cases}
\end{equation}

\begin{lemma}[Coefficient and potential properties]\label{nn:properties}
The functions $\phi_\theta,\psi_\theta$ are strictly increasing and
concave. Their logarithmic derivatives $zf'(z)/f(z)$ exceed $1/2$, the ratio
$\phi_\theta(z)/z^\nu$ decreases, and
\begin{equation}\label{nn:charge-curvature}
 -\frac{z\psi_\theta''(z)}{\psi_\theta'(z)}
 \le1-\frac9{16}.
\end{equation}
The function
$E(B)=1-d\log\chi_\theta(B)/d\log B$ is at least one and
nonincreasing. Also
\begin{equation}\label{nn:inflation}
 e^\theta[c(b)-e(b)]\le\chi_\theta(B(b)).
\end{equation}
One can fix $C_3$, uniformly in $\theta$, so that
\begin{equation}\label{nn:charge}
 \phi_\theta(\Delta(b))\le\psi_\theta(B(b))\qquad(b\ge B_*).
\end{equation}
\end{lemma}
\begin{proof}
First $5/4<p<7/4$, since
$(1+\sqrt2)^4>2^5$ and $(1+\sqrt5)^4<2^7$.
Thus $4/7<\nu<4/5$.
We also have
\begin{equation}\label{nn:parameter-bound}
 \frac{10\chi_0}{D_{\chi_0}p^2}<2.
\end{equation}
Indeed, with $z=\sqrt{1+\chi_0}$ the left side is
$5\log2(1-1/z)/\log(1+z)^2$.
For $z\le7/4$, the bounds $\log2<7/10$ and
$\log(1+\sqrt2)>22/25$ make it less than $1875/968<2$.
For $z\ge7/4$, use $\log(11/4)>1$ and
$1-1/\sqrt5<553/1000$ to obtain $3871/2000<2$.
These estimates follow from the exponential series and
\[
 \log(1+\sqrt2)
 >2\left(u+\frac{u^3}{3}+\frac{u^5}{5}\right)
 =\frac{254\sqrt2-346}{15}>\frac{22}{25},\qquad u=\sqrt2-1.
\]
In particular $A<\pi^2/20<1/2$.

Both potentials, apart from a positive constant, have the form
\[
 f(z)=z^\nu\ell(z)^{-\alpha}
 \exp\left\{\frac{16(\log\ell(z)+1)}{\ell(z)}\right\},
 \qquad \alpha\in\{A,A+4\nu\}\subset(0,4).
\]
Put $v=z/(H_0+z)$ and
$h(J)=\alpha/J+16\log J/J^2$. For $J\ge1024$,
$0<h<1/200$, $h'<0$, and $-h'<1/200$.
If $q=zf'/f$, direct differentiation gives
\[
 q=\nu-vh(\ell),\qquad
 zq'=-v(1-v)h(\ell)-v^2h'(\ell).
\]
It follows that $1/2<q<4/5$, $zq'<1/200$, and
$q^2-q+zq'<-4/25+1/200<0$.
These prove strict increase and concavity; continuity at zero
extends concavity to the closed half-line.
For $\psi_\theta$, the bound $zq'\ge-h/4$ also gives
\[
 q+\frac{zq'}q>\frac47-\frac1{200}-\frac1{400}
 >\frac9{16}.
\]
This is \eqref{nn:charge-curvature}. The formula for $q$ proves
the assertion about $\phi_\theta(z)/z^\nu$.

For $t\ge4096$,
\[
 \widehat c'=-\frac{C_0}{t^2}
              +\frac{24C_0(1-2\log t)}{t^3}<0,\qquad
 \widehat c''=\frac{2C_0}{t^3}
              +\frac{24C_0(6\log t-5)}{t^4},
\]
and $|\widehat c'|\le2C_0/t^2$.
Consequently
$\widehat c''\widehat c-(\widehat c')^2
\ge2C_0/t^3-4C_0^2/t^4>0$.
This proves that $E=1-\widehat c'/\widehat c$ is at least one
and decreasing above $B_*$. The extension in \eqref{nn:chi}
matches its value and first derivative and has constant $E$ below
$B_*$. Monotonicity of $c$, $B(b)\le b$, and the downward extension
give \eqref{nn:inflation}.

Finally \eqref{nn:moved-mass} and the explicit potentials imply,
uniformly in $\theta$,
\[
 \frac{\phi_\theta(\Delta(b))}{\phi_\theta(B(b))}
 \sim2^\nu[\log B(b)]^{-4\nu}.
\]
To verify uniformity, note that $\Delta(b)/B(b)\sim2/(\log B(b))^4$,
$\log \Delta(b)/\log B(b)\to1$, and both exponents range in compact
intervals. The final exponential factor in \eqref{nn:potential}
tends to one. Choose $C_3$ for all sufficiently large $b$; the
remaining compact interval is covered by a finite enlargement,
using positivity and continuity.
\end{proof}

\begin{lemma}[Critical scalar inequality]\label{nn:scalar}
For the fixed $C_3$ above, there is a fixed $a\ge3B_*$ such that,
uniformly in $\theta$,
\begin{equation}\label{nn:scalar-relation}
 x,y\ge a,\quad B>0,\quad w=x+y+B-a,\quad
 wB=\chi_\theta(B)xy
 \quad\Longrightarrow\quad
 \phi_\theta(w)+\psi_\theta(B)\le\phi_\theta(x)+\phi_\theta(y).
\end{equation}
\end{lemma}
\begin{proof}
We use the following parameterized form of Ye--Liu's silver inequality
\cite[Lemma~3.9 and Appendix~B.6]{yl-silver}; its constant-coefficient
splitting analogue appears in Jung--Cho--Yun~\cite[Lemma~C.4]{jcy}. If
$p=\log_2(1+\sqrt{1+\chi_0})$, then
\begin{equation}\label{nn:silver-scalar}
 t^p+(1-t)^p+\chi_0[t(1-t)]^p\le1\qquad(0\le t\le1),
\end{equation}
with equality in the interior only at $t=1/2$.
On $(0,1/2)$ the derivative has the sign of
$g(t)=(1-t)^{1-p}-t^{1-p}+\chi_0(1-2t)$.
This function is strictly concave, tends to $-\infty$ at zero,
and has $g(1/2)=0$ and
$g'(1/2)=2^{p+1}(p+1-2^p)<0$.
Thus the left side of \eqref{nn:silver-scalar} first decreases
and then increases between its equal endpoint values at $0$ and
$1/2$. Symmetry proves the claim and its strictness.

Assume $x\le y$. The scalar relation gives
\[
 \frac{B}{\chi_\theta(B)}\le x\le
 \frac{1+\sqrt{1+\chi_\theta(B)}}{\chi_\theta(B)}B.
\]
Since $\chi_\theta\ge1$, it forces
$B\ge a/(1+\sqrt2)$. Increasing $a$ therefore makes $B$
exceed any required fixed threshold. Thereafter
$\chi_\theta(B)\le5$ and $B/5\le x\le(1+\sqrt2)B$.
If $y/x\ge10^5$, concavity and the decreasing slowly varying
factor give
\[
 \phi(w)-\phi(y)
 \le\phi'(y)(x+B)
 \le6\nu\frac{x}{y}\phi(y)
 \le6\nu(y/x)^{\nu-1}\phi(x)<\frac12\phi(x).
\]
Also $\phi(x)\ge\phi(B)/5$. This leaves at least
$\phi(B)/10$, whereas $\psi(B)/\phi(B)\to0$ uniformly.

It remains to treat the compact ratio range $1\le y/x\le10^5$.
Write $T=\log B$, $X=x/B$, $Y=y/B$, and
\[
 Z=\sqrt{(X+Y)^2+4\chi_0XY},\qquad W=\frac{X+Y+Z}{2}.
\]
The positive root $w_0$ of
$w_0^2=(x+y)w_0+\chi_\theta(B)xy$ is at least $w$.
Uniform Taylor expansion on the compact set
$1/5\le X\le1+\sqrt2$, $X\le Y\le10^5X$ gives
\begin{equation}\label{nn:scalar-expansion}
 \frac{\phi(x)+\phi(y)-\phi(w_0)}{\phi(B)}
 =F_0+\frac{F_1}{T}
       +\frac{\log T}{T^2}F_2+O(T^{-2}),
\end{equation}
where
\[
 F_0=X^\nu+Y^\nu-W^\nu,\quad
 S=W^\nu\log W-X^\nu\log X-Y^\nu\log Y,\quad
 J=\chi_0\nu W^{\nu-1}\frac{XY}{Z},
\]
\[
 F_1=AS-C_0J,\qquad F_2=16S-24C_0J.
\]
For completeness, the two expansions giving this identity are
\[
 \frac{w_0}{B}
 =W+\frac{C_0\chi_0XY}{TZ}
       +\frac{24C_0\chi_0XY\log T}{T^2Z}+O(T^{-2}),
\]
\[
 \frac{\phi(Bt)}{\phi(B)}
 =t^\nu\left[
 1-\frac{A\log t}{T}
 -\frac{16\log t\log T}{T^2}
 +\frac{A(A+1)(\log t)^2}{2T^2}
 +O\left(\frac{\log T}{T^3}\right)\right]
\]
for $t$ in any fixed compact positive interval.
Replacing $\log(H_0+Bt)$ by $T+\log t$ costs $O(H_0/B)$.
All root, logarithm, and power derivatives are bounded on the
compact ranges, so the remainders are uniform.

Inequality \eqref{nn:silver-scalar} implies $F_0\ge0$, with
equality exactly when $X=Y$. To see the equivalence, set
$R=(X^\nu+Y^\nu)^{1/\nu}$ and
$t=X^\nu/(X^\nu+Y^\nu)$ in \eqref{nn:silver-scalar};
it gives $R^2\ge(X+Y)R+\chi_0XY$.
Near equality write $X=Me^{-r}$, $Y=Me^r$. Then
\[
 F_0=M^\nu G(r),\qquad
 G(r)=2\cosh(\nu r)
       -\left(\cosh r+\sqrt{\cosh^2r+\chi_0}\right)^\nu,
\]
\[
 G(0)=G'(0)=0,\qquad
 G''(0)=2\nu(\nu-1/z_0)>0.
\]
Indeed $\log_2(1+z)<z$ for $z>1$, by differentiating
$z\log2-\log(1+z)$. Compactness gives a uniform lower bound
$F_0\ge c r^2$ in a fixed neighborhood of balance.
At balance,
\[
 S=2M^\nu\log\rho,\quad
 J=\frac{\chi_0\nu M^\nu}{z_0\rho},\quad F_1=0.
\]
The function $F_1$ is smooth and even in $r$; hence
$|F_1|\le C r^2$ there. Moreover
\[
 F_2(M,0)=2M^\nu\log\rho
       \left(16-\frac{24C_0\chi_0}
                         {D_{\chi_0}p^2}\right)>0,
\]
uniformly, since \eqref{nn:parameter-bound} bounds the subtracted
term by $24C_0/5=6\pi^2/5<12$.
Reduce the balanced neighborhood so that $F_2$ remains uniformly
positive. For large $T$, $F_0+F_1/T\ge0$ there, and its positive
$\log T/T^2$ term dominates the $O(T^{-2})$ remainder.
Outside this neighborhood, $F_0$ has a positive compact minimum.
Together the two regions give
\[
 \phi(x)+\phi(y)-\phi(w)
 \ge c\,\phi(B)\frac{\log\log B}{(\log B)^2}.
\]
Finally $4\nu>16/7>2$, so this dominates $\psi(B)$ uniformly.
Choose $a$, after $C_3$, large enough that the forced lower bound
on $B$ exceeds the common threshold. This proves
\eqref{nn:scalar-relation}.
\end{proof}

\subsection{Weighted splitting and fixed gaps}

For a chronological list of candidates, a selection $T$ partitions
the unselected candidates and fixed gaps into masses $s_i(T)$
preceding the selected candidates and a final mass $s_{\rm tail}(T)$.
The next lemma adapts the tight-set splitting argument of
Jung--Cho--Yun~\cite[Section~3 and Appendix~C]{jcy} and its weighted form in
Ye--Liu~\cite[Lemma~3.7 and Appendix~B.4]{yl-silver} to a size-dependent
coefficient and concave potentials.

\begin{lemma}[Weighted splitting]\label{nn:weighted}
Let $\phi,\psi$ be increasing concave functions, continuous and zero
at the origin and twice differentiable on $(0,\infty)$, with positive
first derivatives. Suppose
$-z\psi''(z)/\psi'(z)\le1-r$ for some $r>1/2$.
Let $\chi>0$ be continuously differentiable and piecewise twice
differentiable, with
$E(B)=1-d\log\chi(B)/d\log B\ge1$ nonincreasing, and with
$B/\chi(B)$ increasing from zero to infinity.
Assume the scalar implication \eqref{nn:scalar-relation}.
Fix $g_0,\ldots,g_m\ge0$, candidate sizes $B_1,\ldots,B_m>0$,
and $\Lambda\ge a$. Define
\[
 C_\Lambda(T)=(\Lambda+s_{\rm tail}(T))
       \prod_{i\in T}\frac{\chi(B_i)(a+s_i(T))}{B_i},
 \qquad W=C_\Lambda(\varnothing)
          =\Lambda+\sum_{j=0}^m g_j+\sum_{i=1}^m B_i.
\]
If the empty set minimizes this cost, then
\begin{equation}\label{nn:weighted-bound}
 \phi(W)+\sum_{i=1}^m\psi(B_i)
 \le\sum_{j=0}^{m-1}\phi(a+g_j)+\phi(\Lambda+g_m).
\end{equation}
\end{lemma}
\begin{proof}
We induct on $m$, with equality for $m=0$. For fixed gaps maximize
the left side of \eqref{nn:weighted-bound} over candidate sizes
subject to $C_\Lambda(T)\ge W$ for every $T$.
The singleton constraint, with
$x_i=a+\text{mass before }i$ and
$y_i=\Lambda+\text{mass after }i$, is
$WB_i\le\chi(B_i)x_iy_i$ and $W=x_i+y_i+B_i-a>y_i$.
It bounds $B_i/\chi(B_i)<x_i$ successively in chronological
order. Multiplying each subset constraint by
$\prod_{i\in T}B_i/\chi(B_i)$ extends it continuously to zero
sizes. Constraints containing a zero size are then automatic;
the remaining constraints are those of the reduced problem.
The feasible set is compact. At a zero size, deletion merges its
neighboring fixed gaps; subadditivity and monotonicity of $\phi$
make the reduced right side no larger than the original one.
The induction hypothesis treats this boundary.

At an interior maximum, some nonempty set is tight: otherwise
increasing one size slightly increases the objective and preserves
all inequalities. We give the needed tight-set property directly.
Inserting a candidate of size $B$ into a gap with left mass $\ell$
and right terminal mass $y\ge a$ multiplies the cost by
\begin{equation}\label{nn:aux-insertion}
 \frac{\chi(B)(a+\ell)y}{B(\ell+B+y)}.
\end{equation}
This ratio strictly increases in both $\ell$ and $y$.
Enlarging the background selection reduces those two masses.
Multiplying successive insertion ratios therefore gives
\[
 C_\Lambda(A\cup B)C_\Lambda(A\cap B)
 \le C_\Lambda(A)C_\Lambda(B).
\]
If $A,B$ are disjoint and nonempty, the inequality is strict:
the first insertion from $B$ has a strictly shorter left or right
gap when $A$ is present than when the background is empty.
Thus tight sets are closed under union and intersection, and two
nonempty tight sets cannot be disjoint. An inclusion-minimal
nonempty tight set is contained in every nonempty tight set.

Put $L(B)=E(B)/B=1/B-(\log\chi)'(B)$.
Suppose this common set contains two unequal sizes $u<v$.
Perturb them by $(-t,qt)$, leaving the other sizes fixed.
Every nonempty tight cost has derivative
$W[L(u)-qL(v)]$, whereas the empty cost has derivative $q-1$.
All tight constraints gain slack if
\[
 q<A_*:=\frac{L(u)+1/W}{L(v)+1/W}.
\]
The objective increases if
$q>D_*:=[\phi'(W)+\psi'(u)]/[\phi'(W)+\psi'(v)]$.
The hypotheses imply
\[
 A_*\ge\frac{v(W+u)}{u(W+v)}
      >\sqrt{v/u}>(v/u)^{1-r}
      \ge\frac{\psi'(u)}{\psi'(v)}\ge D_*.
\]
For the strict middle comparison use $W>u+v$; after setting
$z=\sqrt{v/u}>1$, the remaining numerator is
$(z-1)(z^2-z+1)>0$.
The derivative ratio follows by integrating the hypothesis on
$\psi''/\psi'$. A choice $D_*<q<A_*$ contradicts maximality.

For two equal sizes $b$, perturb to $b-t$ and
$b+t+t^2/(2b)$. Since $L'\le-L/B$, the quadratic increase of
their log factor product has coefficient
$-L(b)/(2b)-L'(b)\ge1/(2b^2)$.
Every tight cost minus $W$ gains at least
$(W-b)t^2/(2b^2)+o(t^2)$, while the objective coefficient is
\[
 \frac{\phi'(W)}{2b}+\frac{\psi'(b)}{2b}+\psi''(b)>0.
\]
The integrated inequality for $L$ gives the same lower expansion
at a joining point of $\chi$.
All nontight inequalities retain their slack for small perturbations,
since there are finitely many.
This again contradicts maximality.

A tight singleton therefore exists. At that index the left and
right empty subproblem costs $x,y\ge a$ satisfy
$W=x+y+B-a$ and $WB=\chi(B)xy$.
Both subproblems have empty-set optimality: replacing either side
in the tight singleton selection would otherwise lower the full
cost. Apply the scalar inequality and the induction hypothesis
to the two sides. Their fixed-gap sums partition the right side
of \eqref{nn:weighted-bound}; their correction terms, together with
$\psi(B)$, give its left side.
\end{proof}

We use the change of variables and cancellation of moved checkpoint mass
from Ye--Liu~\cite[Lemmas~3.6 and 3.8; Appendices~B.3 and B.5]{yl-silver},
with the coefficient and potentials defined above.

\begin{proposition}[Selection with fixed gaps]\label{nn:fixed-gap}
Fix $C_3$ as in Lemma~\ref{nn:properties}, and then fix $a\ge3B_*$
large enough for Lemma~\ref{nn:scalar}. For every
$0\le\theta\le\log4$, every $m\ge0$, every fixed
$g_0,\ldots,g_m\ge0$, and every $\lambda\ge a$, set
\[
 \Psi^\theta_\lambda(T)
 =(\lambda+s_{\rm tail}(T))
       \prod_{i\in T} e^\theta K_{b_i}(s_i(T)),
\]
where only candidates $b_i\ge B_*$ may be selected.
If $V_\lambda$ is the supremum over all nonnegative candidate sizes
of the minimum cost, then
\begin{equation}\label{nn:fixed-gap-bound}
 \phi_\theta(V_\lambda)
 \le\sum_{j=0}^{m-1}\phi_\theta(a+g_j)
       +\phi_\theta(\lambda+g_m).
\end{equation}
\end{proposition}
\begin{proof}
The induction is simultaneous over all fixed-gap vectors and all
terminal weights $\lambda\ge a$. It is immediate for $m=0$.
For an eligible inserted size $b$, the original insertion ratio is
\begin{equation}\label{nn:original-insertion}
 \frac{e^\theta c(b)(a+\ell+\Delta(b))y}
             {b(\ell+b+y)},\qquad y\ge a.
\end{equation}
It increases strictly in each adjacent mass: the derivative signs
are $b+y-a-\Delta(b)>0$ and $\ell+b>0$.
If an added checkpoint changes the next selected checkpoint, its
new right terminal offset is $a+\Delta(b_{\rm new})$; the old right
mass included the full $b_{\rm new}>\Delta(b_{\rm new})$.
Thus right mass still decreases when the background selection
is enlarged. The tight-set conclusions in the proof of
Lemma~\ref{nn:weighted} hold for these costs as well.
Also $K_b(S)$ strictly decreases in its own size $b$.

For $b\le a/2$, the ratio in \eqref{nn:original-insertion} is at
least
$a^2/[b(a+b)]\ge4/3$, so such a size never occurs in a minimum.
Unselectable sizes have the same property by definition.
Deleting a size $b\le a$ and merging its two gaps is covered by
\[
 \phi(a+g_L+g_R+b)\le\phi(a+g_L)+\phi(a+g_R);
\]
at the terminal gap replace the second $a$ by $\lambda$.
These follow from subadditivity. Thus the induction treats the
eligibility boundary, and the minimum cost is continuous across it.

It remains to consider sizes $b_i>a/2$. The supremum on this
region is finite. To see this, select a largest candidate.
Its preceding mass is at most the total fixed mass plus $m-1$
times that size, so its factor is uniformly bounded.
The induction hypothesis bounds the minimum on its suffix.
If some sizes tend to infinity, pass to a subsequence and select
the first divergent one. Its prefix remains bounded and its
factor tends to zero, while its suffix minimum is uniformly
bounded by induction. The full minimum then tends to zero.
Consequently a violation of \eqref{nn:fixed-gap-bound} would have
an interior maximum with all sizes greater than $a/2$.

At such a maximum both the empty set and a nonempty set are
minimizers. If only the empty set were minimizing, increasing a
size would improve the minimum. If every minimizing set were
nonempty, their common candidate could be decreased: its selected
factor strictly increases in every minimizing cost, again improving
the minimum. Finite-set continuity justifies both perturbations.
Write $W$ for the empty cost at this maximum and choose a nonempty
tight selection $T$.

For each $i\in T$, move $\Delta_i=\Delta(b_i)$ into its preceding gap and
replace $b_i$ by $B_i=b_i-\Delta_i$. This preserves every subset's
total skipped mass and changes its selected factor to
\[
 \frac{e^\theta(c(b_i)-e(b_i))}{B_i}
                 (a+s_i+\Delta_i).
\]
Inflating its coefficient to $\chi_\theta(B_i)$ preserves
empty-set optimality by \eqref{nn:inflation}.
Treat the original unselected candidates as part of the fixed
gaps and apply Lemma~\ref{nn:weighted}. If $u_i$ are the original
masses before the selected indices and $u_{\rm tail}$ the final
mass, this gives
\[
 \phi(W)+\sum_{i\in T}\psi(B_i)
 \le\sum_{i\in T}\phi(a+\Delta_i+u_i)
          +\phi(\lambda+u_{\rm tail}).
\]

Original tightness supplies an induction problem in each original
interval between selected indices. The next selected factor is
a fixed positive multiple of $a+\Delta_i+s_i$, so the terminal weight
in that interval is exactly $a+\Delta_i$. Its empty selection is
optimal; otherwise $T$ could be improved. The final interval uses
terminal weight $\lambda$. Apply the induction hypothesis to these
smaller original problems. Their original fixed gaps partition
$g_0,\ldots,g_m$. At index $i$ the additional term is
\[
 \phi(a+g+\Delta_i)-\phi(a+g)\le\phi(\Delta_i)\le\psi(B_i).
\]
These increments are bounded by the terms $\psi(B_i)$ on the left, so
$\phi(W)$ is at most the right side of
\eqref{nn:fixed-gap-bound}, contradicting the violation.
\end{proof}

\begin{lemma}[Inverse potential and prefix bounds]\label{nn:inverse}
For $k\ge1$ define
\begin{equation}\label{nn:lambda}
 \lambda_{k,\theta}
 =\phi_\theta^{-1}\bigl((k+1)\phi_\theta(a+1)\bigr).
\end{equation}
For $k\ge1$ and $0\le\theta\le\log4$,
\[
 a k^{p_\theta}\le\lambda_{k,\theta}\le(a+1)(k+1)^2.
\]
As $k\to\infty$, uniformly in $\theta$,
\[
 \log\lambda_{k,\theta}
 =p_\theta\log k+\kappa_\theta\log\log k+O(1),
\]
and $|\partial_\theta\log\lambda_{k,\theta}|=O(\log k)$.
If there are at most $k$ candidates and their fixed gaps have total
mass at most $27k/64$, then every original candidate prefix has
\begin{equation}\label{nn:prefix-budget}
 \min_T\Psi^\theta_\mu(T)
 \le4\max(\lambda_{k,\theta},\mu)\qquad(\mu\ge a).
\end{equation}
\end{lemma}
\begin{proof}
The bound $z\phi'(z)/\phi(z)>1/2$ implies $\phi(4t)\ge2\phi(t)$ and
$\lambda\le(a+1)(k+1)^2$.
The decreasing ratio $\phi(t)/t^{1/p}$ gives
$\lambda\ge(a+1)(k+1)^p\ge ak^p$.
These bounds first give $\log\lambda=\Theta(\log k)$.
Taking logarithms of \eqref{nn:lambda} and substituting this
comparison proves the displayed expansion, uniformly in $\theta$.
The exponential correction in \eqref{nn:potential} is bounded
and tends to one. If $q_\theta(z)=z\phi_\theta'(z)/\phi_\theta(z)$,
implicit differentiation gives
\[
 \partial_\theta\log\lambda
 =\frac1{q_\theta(\lambda)}
 \left[
 \frac{p_\theta'}{p_\theta^2}\log\frac{\lambda}{a+1}
 +A_\theta'\log\frac{\ell(\lambda)}{\ell(a+1)}
 \right],
\]
which proves the derivative bound.

Pad the fixed-gap list to length $k+1$ with zeros.
Concavity gives
$G:=\sum_j\phi(a+g_j)\le
(k+1)\phi(a+27k/[64(k+1)])\le\phi(\lambda)$.
For every prefix, Proposition~\ref{nn:fixed-gap} at terminal
weight $\mu$ has right side at most $G+\phi(\mu)$:
use subadditivity for the terminal term.
This is at most $2\phi(\max(\lambda,\mu))$, hence
\eqref{nn:prefix-budget}.
\end{proof}

\subsection{A finite insertion theorem}

For $C>E\ge0$, $E<1$, let $x>e$ solve
$x(\log x-1)=C-E$ and put $u(C,E)=2C/x$.
The tangent inequality for the logarithm gives
\begin{equation}\label{nn:affine-tangent}
 2\log(Cz+E)\le u(C,E)(1+z)\qquad(z\ge0).
\end{equation}
Indeed, the tangent at $x$ has constant term
$2\log x+2E/x-2=2C/x$.
Equality holds at $z=(x-E)/C>0$.
For $H>64a$, define
\begin{equation}\label{nn:insertion-coefficient}
 C_H=e^\theta c(H)\frac{H-a}{H},\qquad
 E_H=e^\theta e(H),\qquad u_H=u(C_H,E_H).
\end{equation}
Our fixed choice $a\ge3B_*$ ensures $C_H>E_H$, $E_H<1$.
Also $C_H\ge63/64$, so \eqref{nn:affine-tangent} at $z=3$,
or its equality characterization, gives
$u_H\ge\frac12\log(189/64)>1/2$.

\begin{theorem}[Finite checkpoint insertion]\label{nn:finite}
Use the fixed constants and functions above. Let
$0\le\theta\le\log4$, $N\ge k\ge2$, $t=\log k$,
$p=p_\theta$, $\lambda=\lambda_{k,\theta}$, and $K=2N+1$.
Suppose an integer $M\ge1$ and a real $H$ satisfy
\[
 H\ge k^2,\qquad H>64a,\qquad
 M\log(1+H/k^2)\ge1+\frac{2-p}{2}t.
\]
If $d\ge M+1$ and
\begin{equation}\label{nn:finite-condition}
 2\theta(d-1)\ge
 \log(\lambda/a^2)+\log H+u_H\frac{MH}{H-a},
\end{equation}
then
\begin{equation}\label{nn:finite-bound}
 V^+_{N,d}\ge\frac{k^2}{128\lambda(2N+1)^2}.
\end{equation}
\end{theorem}
\begin{proof}
Fix a nonnegative schedule with worst-case gap $w$ strictly below
the proposed bound and scale its steps by $\zeta=k^2/K^2$.
Write $s_j=\zeta h_j$. Lemma~\ref{lem:cutoff} supplies at most
$k$ positive candidates whose complementary fixed-gap mass is at
most $27k/64$. Its hypothesis holds because
$w<k^2/(128\lambda K^2)<k^2/(2K^2)$.
Using Lemma~\ref{lem:spectral} at $y=1/K$, and
$\lambda\ge ak^p$, gives
\[
 \sum_j\log(1+s_j/k^2)
 \le K\arsinh(1/K)+\log(K\sqrt{2w})
 <1+\frac{2-p}{2}t=:B_t.
\]
Let $\mathcal E=\{j:s_j>H\}$, $m=|\mathcal E|$, and let
$R$ be the sum of the other steps. Concavity of
$\log(1+x/k^2)$ on $[0,H]$ and monotonicity above $H$ imply
\[
 \log(1+x/k^2)\ge
 \frac{\min(x,H)}{H}\log(1+H/k^2).
\]
Consequently
\begin{equation}\label{nn:coupled-mass}
 R+mH\le MH.
\end{equation}
Every exceptional step is a candidate, since its size
$H\ge k^2>27k/64$ exceeds the total omitted candidate mass.

Choose a minimizing selection $I$ at terminal weight $\lambda$.
Lemma~\ref{nn:inverse} gives $\Psi^\theta_\lambda(I)\le4\lambda$.
Write $A(I)=\prod_{i\in I}K_{b_i}(s_i)^{-1}$ and let $T$ be
its last gap. Since
$\Psi^\theta_\lambda(I)=e^{\theta|I|}(\lambda+T)/A(I)$ and
\[
 \frac{(\lambda+T)^2}{4(1+T)}\ge\lambda-1,
\]
its realized objective is at least $1/(32\lambda)$ whenever
$|I|\le d-1$. This contradicts the assumption on $w$ after
rescaling by \eqref{eq:scale}.

Otherwise $|I|\ge d$. Let $I_r$ be the first $r$ selected
checkpoints. The integer $|I_r\cup\mathcal E|$ starts at
$m\le M\le d-1$, eventually exceeds $d-1$, and increases by
zero or one. Choose its largest fitting prefix $P=I_r$.
There is a following selected checkpoint, and with
$j=|\mathcal E\setminus P|$,
\begin{equation}\label{nn:actual-count}
 r+j=d-1.
\end{equation}
If the next selected size is $b_{\rm next}$, put
$\mu=a+\Delta(b_{\rm next})$.
Its factor is a fixed multiple of $\mu+u_P$, where $u_P$
is the mass following $P$ in the original candidate prefix.
Replacing that prefix in $I$ proves exact prefix optimality at
terminal weight $\mu$. Therefore \eqref{nn:prefix-budget} gives
\begin{equation}\label{nn:prefix-amplification}
 A(P)\ge\frac{e^{\theta r}}4
                 \frac{\mu}{\max(\lambda,\mu)}
       \ge\frac{e^{\theta r}a}{4\lambda}.
\end{equation}
The last inequality also holds when $P$ is empty.

Insert the $j$ missing exceptional checkpoints in chronological
order. Their preceding unselected masses $v_i$ are ordinary and
pairwise disjoint: every earlier exceptional step is already
selected when a later one is inserted. The final tail is ordinary
and disjoint from these intervals, so
\begin{equation}\label{nn:disjoint-tail}
 \sum_i v_i+T\le R.
\end{equation}
Old selected factors decrease when their preceding gaps shrink.
For each inserted $b_i>H$, decreasing $c,e$ give
\[
 e^\theta K_{b_i}(v_i)
 \le C_H\frac{a+v_i}{H-a}+E_H.
\]
Apply \eqref{nn:affine-tangent}, sum, and use
\eqref{nn:coupled-mass}--\eqref{nn:disjoint-tail}:
\[
 2\theta j+2\sum_i\log K_{b_i}(v_i)
 \le u_H\frac{jH+\sum_i v_i}{H-a}
 \le u_H\frac{MH-T}{H-a}.
\]
For every $T\ge0$,
\[
 (1+T)e^{-u_HT/(H-a)}
 \le1+\frac{H-a}{e u_H}\le H,
\]
using $u_H>1/2$ and $H>64a\ge128$.
Combining this with \eqref{nn:actual-count},
\eqref{nn:prefix-amplification}, and the exact objective
\eqref{nn:objective}, the selection $P\cup\mathcal E$ has value
at least
\[
 \frac{e^{2\theta(d-1)}a^2}
 {64\lambda^2H\exp\{u_HMH/(H-a)\}}
 \ge\frac1{64\lambda}.
\]
It has exactly $d-1$ checkpoints and uses at most $d$ coordinates.
Rescaling contradicts $w<\zeta/(128\lambda)$.
\end{proof}

Define the positive Lambert function by
$W(z)e^{W(z)}=z$, and set
\begin{equation}\label{nn:shortening}
 u_\theta=2W(e^{\theta-1}),\qquad
 \eta_\theta=\sqrt{2(2-p_\theta)u_\theta}.
\end{equation}
\begin{corollary}[Asymptotic insertion bound]\label{nn:shortening-cor}
There are fixed $t_0,C>0$ such that, uniformly for
$0\le\theta\le\log4$, the bound \eqref{nn:finite-bound} holds
whenever $N\ge k$, $t=\log k\ge t_0$,
$d\ge M+1$, where
\[
 M=\left\lceil\sqrt{\frac{1+(2-p_\theta)t/2}{u_\theta}}\right\rceil,
\]
and
\begin{equation}\label{nn:asymptotic-condition}
 2\theta(d-1)\ge
 (p_\theta+2)t+\kappa_\theta\log t+\eta_\theta\sqrt t+C.
\end{equation}
\end{corollary}
\begin{proof}
Put $B_t=1+(2-p_\theta)t/2$ and
$H=k^2\exp(B_t/M)$. Then
$M\log(1+H/k^2)>B_t$ and $H>64a$ for large fixed $t_0$.
The defining equation for $u(C,E)$ is smooth on a neighborhood
of the compact set $(C,E)=(e^\theta,0)$.
Since $c(H)=1+O(1/\log H)$ and
$e(H)=O((\log H)^{-4})$,
\[
 u_H\frac{H}{H-a}=u_\theta+O(1/\log H)
\]
uniformly. Here $M=\Theta(\sqrt t)$, so
\[
 \frac{B_t}{M}+u_H\frac{MH}{H-a}
 \le2\sqrt{B_tu_\theta}+u_\theta+O(M/t)
 =\eta_\theta\sqrt t+O(1).
\]
Insert the uniform inverse expansion from Lemma~\ref{nn:inverse}
into \eqref{nn:finite-condition}.
\end{proof}

\begin{proof}[Proof of Theorem~\ref{nn:joint}]
First take all $N$ steps as candidates, all fixed gaps zero, and
$\theta=0$. Choose $\lambda$ from $\phi_0(\lambda)=N\phi_0(a)$.
Proposition~\ref{nn:fixed-gap} and $\phi_0(4t)\ge2\phi_0(t)$ give a
selection with $\Psi^0_\lambda\le4\lambda$.
The objective calculation in the proof of Theorem~\ref{nn:finite}
gives $1/(32\lambda)$ in at most $N+1$ coordinates.
Inverting the explicit potential,
\[
 \lambda\asymp N^s[\log(N+2)]^{sA_0},\qquad
 sA_0=\frac{\pi^2}{4D s}=\kappa_0.
\]
This proves \eqref{nn:full-dimension}; adjusting a fixed constant
covers the initial horizons.

For the joint bound set $k=N$ in
Corollary~\ref{nn:shortening-cor}. Choose the small positive
solution of
\begin{equation}\label{nn:theta-equation}
 2\theta(d-1)
 =(p_\theta+2)L+\kappa_\theta\log L+\eta_\theta\sqrt L+C.
\end{equation}
For a sufficiently large fixed $C_d$ and all large $N$ this
solution exists uniquely in a fixed small interval:
the derivative of the right side is $O(L)$, while that of the
left side is $2(d-1)$. The difference is negative at zero and
positive at the fixed upper endpoint. Also
$\theta=O(L/d)$ and $d\ge M+1$.
Direct differentiation gives
\[
 p_\theta'=\frac{1-(1+e^\theta)^{-1/2}}{2\log2},\qquad
 p_\theta=s+\theta/D+O(\theta^2).
\]
The smooth functions $\kappa_\theta,\eta_\theta$ and
\eqref{nn:theta-equation} yield
\[
 \theta L=\frac{s+2}{2}X
       +O\left(\frac{X}{\sqrt L}+\frac{X^2}{L}\right).
\]
Here $X\log L/L$ is absorbed in $X/\sqrt L$.
Lemma~\ref{nn:inverse} now gives
\[
 \log\lambda_{N,\theta}
 =sL+\kappa_0\log L+a_+X
       +O\left(1+\frac{X}{\sqrt L}+\frac{X^2}{L}\right).
\]
Apply \eqref{nn:finite-bound} and $(2N+1)^2\le9N^2$.
Finally $X/\sqrt L\le1+X^2/L$ gives \eqref{nn:joint-bound}
after changing $c,C$.
\end{proof}

\subsection{Logarithmic and sublogarithmic dimensions}

For $0<\theta\le\log4$, put
\[
 \beta_\theta=2-p_\theta,\qquad
 b_\theta=\frac{2\theta}{p_\theta+2},\qquad
 g_\theta=\beta_\theta b_\theta.
\]
\begin{theorem}[Optimized dimension curve]\label{nn:curve}
There is a unique $\theta_*\in(0,\log4)$ satisfying
\begin{equation}\label{nn:optimizer}
 4-p_{\theta_*}^2=4\theta_*p_{\theta_*}'.
\end{equation}
Write $g_*=g_{\theta_*}$ and $c_*=1/b_{\theta_*}$, and define
\[
 E_+(c)=
 \begin{cases}
 2-g_*c,&0<c\le c_*,\\
 p_{\theta_c},&c\ge c_*,
 \end{cases}
 \qquad 2c\theta_c=p_{\theta_c}+2,\quad 0<\theta_c\le\theta_*.
\]
If $d_N/\log N\to c\in(0,\infty)$, then
$V^+_{N,d_N}\ge N^{-E_+(c)-o(1)}$.
For $d=\lceil c\log N\rceil$ the stronger statement is
\[
 V^+_{N,d}\ge N^{-E_+(c)}
                    \exp\{-O_c(\sqrt{\log N})\}.
 \]
Moreover, for every fixed $\theta\in(0,\log4]$, as
$d\to\infty$ with $d=o(\log N)$,
\begin{equation}\label{nn:sublog}
 \log(N^2V^+_{N,d})\ge
 g_\theta d-q_\theta\sqrt d
 -\frac{4\kappa_\theta}{p_\theta+2}\log d-O_\theta(1),
 \qquad
 q_\theta=
 \frac{2\beta_\theta\sqrt{\beta_\theta\theta u_\theta}}
      {(p_\theta+2)^{3/2}}.
\end{equation}
In particular the leading sublogarithmic gain is
$g_*\approx0.2546088726$.
\end{theorem}
\begin{proof}
Fix $\theta>0$ and put $u=\min(\log N,b_\theta d)$.
For large $u$, choose
$k=\lfloor\exp(u-C_\theta\sqrt u)\rfloor$.
A sufficiently large fixed $C_\theta$ makes
\eqref{nn:asymptotic-condition} hold; its positive margin of
order $\sqrt u$ absorbs the shortening and logarithmic terms.
Also $d\ge M+1$ eventually. The finite theorem gives
\begin{equation}\label{nn:fixed-penalty}
 \log(N^2V^+_{N,d})
 \ge\beta_\theta\min(\log N,b_\theta d)-O_\theta(\sqrt u).
\end{equation}

We optimize this expression explicitly. Its derivative formulas are
\[
 p_\theta'=\frac{1-(1+e^\theta)^{-1/2}}{2\log2},
 \qquad
 p_\theta''=\frac{e^\theta}{4\log2(1+e^\theta)^{3/2}}>0.
\]
The sign of $g_\theta'$ is the sign of
$F(\theta)=4-p_\theta^2-4\theta p_\theta'$.
Since $F'=-(2p_\theta+4)p_\theta'-4\theta p_\theta''<0$,
there is at most one critical point.
We have $F(0)>0$. At $\theta=\log4$,
$p_\theta>3/2$ and
$4\theta p_\theta'=4(1-1/\sqrt5)>2$, so $F(\log4)<0$.
This proves \eqref{nn:optimizer} and unique maximality.
The function $b_\theta$ strictly increases, because
$\theta p_\theta'\le1<p_\theta+2$ on this interval.
Before saturation, the gain in \eqref{nn:fixed-penalty} is
$c g_\theta$; after saturation it is $\beta_\theta$, which
strictly decreases. If $c\le c_*$ the maximum is at $\theta_*$;
if $c>c_*$ it is at the unique saturation point $\theta_c$.
This proves both assertions for logarithmic dimensions.
For the finer sublogarithmic statement, abbreviate
$p=p_\theta$, $\beta=\beta_\theta$, $\kappa=\kappa_\theta$.
Choose an integer $k$ with
\[
 \log k=b_\theta d
 -\frac{\eta_\theta\sqrt{b_\theta}}{p+2}\sqrt d
 -\frac{\kappa}{p+2}\log d-O_\theta(1).
\]
Substitution in \eqref{nn:asymptotic-condition} proves it for
a sufficiently large constant in the last term; all remaining
errors are bounded. Here $k\le N$ and $d\ge M+1$ eventually.
The finite theorem and inverse expansion give
$\log(N^2V^+_{N,d})\ge\beta\log k-\kappa\log\log k-O_\theta(1)$.
The square-root coefficient is
$\beta\eta_\theta\sqrt{b_\theta}/(p+2)=q_\theta$ and the
logarithmic coefficient is
$\kappa+\beta\kappa/(p+2)=4\kappa/(p+2)$.
\end{proof}
