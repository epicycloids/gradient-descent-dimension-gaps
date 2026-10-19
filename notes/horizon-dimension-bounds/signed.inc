\section{Lower bounds for arbitrary real schedules: construction and selection}
\label{sr:section}

To handle arbitrary real schedules \(h\in\R^N\), we combine a global Fenchel
conjugate interpolant with Ye and Liu's running-maximum record
increments~\cite[Lemma~D.1]{yl}. Throughout Sections~\ref{sr:section}
and~\ref{sr:dimension}, we use the increasing kernel
\begin{equation}
  \kappa(z)=
  \begin{cases}
    \sqrt z(1+z), & 0<z\le1,\\
    2z, & z\ge1,
  \end{cases}
  \qquad
  k(z)=\log\kappa(z).
  \label{sr:kernel}
\end{equation}
The function \(k(z)\) is \(C^1\) and strictly concave on \((0,\infty)\), with
elasticity \(1/2\le z\kappa'(z)/\kappa(z)\le1\). In particular,
\begin{equation}
  \frac{\kappa(y)}{\kappa(x)}\ge\frac yx\quad(0<y\le x),
  \qquad
  \kappa(z)\ge\sqrt z\quad(z>0).
  \label{sr:elasticity}
\end{equation}

\subsection{A global conjugate interpolant and transfer to real schedules}

We first record a finite conjugate construction based on the smooth-convex
interpolation framework of Taylor, Hendrickx, and
Glineur~\cite[Sections~2.3--2.5]{thg} that simultaneously controls the gradient
image \(\nabla f(\R^d)\).

\begin{lemma}[Finite conjugate interpolation]
\label{sr:conjugate}
Let \(v_0=0,v_1,\ldots,v_m\) be vectors in \(\R^d\) and let
\(a_0=0,a_1,\ldots,a_m\ge0\). On the polytope
\(C=\operatorname{conv}\{v_0,\ldots,v_m\}\), define \(q:C\to[0,\infty)\) and its
regularized conjugate \(f:\R^d\to\R\) by
\[
  \begin{aligned}
    q(v)&=\min\left\{\sum_{j=0}^m\lambda_j a_j:
      \lambda_j\ge0,\ \sum_{j=0}^m\lambda_j=1,\ \sum_{j=0}^m\lambda_jv_j=v\right\},\\
    f(x)&=\max_{v\in C}\left\{\ip{x}{v}-\frac12\norm v^2-q(v)\right\}.
  \end{aligned}
\]
Then \(f\in\mathcal F_d\), \(f(0)=\min f=0\), and \(\nabla f(\R^d)\subseteq C\).
Moreover, if at some point \(x\in\R^d\) and index \(i\in\{0,\ldots,m\}\),
\begin{equation}
  a_j\ge a_i+\ip{x-v_i}{v_j-v_i}
  \qquad\text{for all }0\le j\le m,
  \label{sr:interpolation}
\end{equation}
then \(\nabla f(x)=v_i\) and \(f(x)=\ip{x}{v_i}-\frac12\norm{v_i}^2-a_i\).
\end{lemma}

\begin{proof}
Because \(q+\frac12\norm{\cdot}^2\) (extended by \(+\infty\) outside \(C\)) is
\(1\)-strongly convex, its Fenchel conjugate \(f\) is convex and differentiable
with \(1\)-Lipschitz gradient \(\nabla f(x)=\argmax_{v\in C}\{\ip{x}{v}-\frac12\norm v^2-q(v)\}\in C\).
Since \(q\ge0\) and \(q(0)=0\) at \(v_0=0\), we have \(f(0)=\min f=0\). If
\eqref{sr:interpolation} holds, the affine function
\(v\mapsto a_i+\ip{x-v_i}{v-v_i}\) minorizes \(a_j\) at every vertex \(v_j\) and
therefore minorizes \(q(v)\) on \(C\); this gives \(q(v_i)=a_i\) and
\(x-v_i\in\partial q(v_i)\), so \(v=v_i\) maximizes
\(\ip{x}{v}-\frac12\norm v^2-q(v)\).
\end{proof}

Adapting the selected-block geometry of Ma--Chen~\cite[Theorem~4.1]{mc} and
Ye--Liu~\cite[Appendix~A]{yl}, we now assemble all selected checkpoint blocks into
a single global interpolant of the form in Lemma~\ref{sr:conjugate}.

\begin{lemma}[Global interpolant for a selected checkpoint subset]
\label{sr:witness}
Let \(s_1,\ldots,s_N\ge0\) be a nonnegative schedule, and select \(q\)
checkpoints \(b_1,\ldots,b_q>2\) in temporal order with intervening unselected
gap sums \(S_1,\ldots,S_q\) and final gap sum \(T\). For every offset \(a\ge1\)
satisfying \(b_i>a\) for all \(1\le i\le q\), there exists a function
\(f\in\mathcal F_{q+1}\) with minimizer \(0\) and an initial point \(x_0\) of
norm \(1\) whose terminal objective value under \(s\) is at least
\begin{equation}
  Q_a(I)=\frac1{4(a+T)}
  \prod_{i\in I}\kappa\left(\frac{a+S_i}{b_i-a}\right)^{-2}.
  \label{sr:envelope}
\end{equation}
Furthermore, every gradient \(g\) queried along the trajectory of \(s\),
including the terminal gradient \(\nabla f(x_N^s)\), satisfies the support
inequality
\begin{equation}
  \ip{g}{v}\le\norm g^2
  \qquad\text{for all }v\in\nabla f(\R^{q+1}).
  \label{sr:gradient-support}
\end{equation}
\end{lemma}

\begin{proof}
For a single two-dimensional block with gap mass \(S\), checkpoint \(b>2\), and
parameter \(\epsilon>0\) satisfying \(b\ge1+\epsilon^{-2}\), set
\[
  g=(\epsilon,-1),
  \qquad
  H=\max\bigl\{\epsilon(S+b),(\epsilon+\epsilon^{-1})(S+1)\bigr\}.
\]
Given a damping parameter \(\delta\in[0,1)\), define
\[
  \rho=\frac{1-\delta}{H},
  \qquad
  z_0=(1,0)-\rho(1+S)g,
  \qquad
  U=1-\rho\epsilon(S+b),
  \qquad
  Y=\rho S.
\]
Then \(z_0\cdot g\ge\epsilon\delta\ge0\), \(((U,Y)-z_0)\cdot g=\rho((1-b)\epsilon^2+1)\le0\),
and \(U\ge\delta\). Consequently, the linear form \(v\mapsto(z-z_0)\cdot v\) is
nonpositive on \([0,\rho g]\) whenever \(z\) lies in either of the two
rectangles
\begin{equation}
  \{z_1\le\delta,\ z_2\ge0\},
  \qquad
  \{z_1\le U,\ z_2\ge Y\}.
  \label{sr:rectangles}
\end{equation}
Along the gap path \(z(u)=(1,0)-\rho ug\) (\(0\le u\le S\)), the residual
\(z(u)-\rho g\) has first coordinate at least \(U+\rho\epsilon(b-1)\ge\delta\),
second coordinate at most \(Y+\rho\), and \((z(u)-z_0-\rho g)\cdot\rho g\ge0\);
after the checkpoint step \(b\), the point is \((U,Y+\rho b)\).

To chain \(q\) such blocks in \(\R^{q+1}\), set \(\delta_1=0\) and
\(\delta_i=1/b_{i-1}\) for \(2\le i\le q+1\), and define inductively \(D_1=1\),
\(\ell_1=0\), \(D_{i+1}=D_i\rho_ib_i\), and \(\ell_{i+1}=D_iY_i\). Embed the
\(i\)th block gradient and height as
\[
  v_i=D_i\rho_i(\epsilon_i e_i-e_{i+1}),
  \qquad
  a_i=(\ell_i e_i+D_iz_{0,i})\cdot v_i\ge0,
\]
where \(z_{0,i}\) lies in the \((i,i+1)\)-plane. For \(q>0\), add a terminal
vertex \(v_{q+1}=ce_{q+1}\) with height \(a_{q+1}=zc\), where
\(z=\ell_{q+1}+D_{q+1}/b_q\), \(E=D_{q+1}(1-1/b_q)\), and \(c=E/(1+2T)\); for
\(q=0\), set \(z=0\), \(E=1\), \(c=(1+2T)^{-1}\), \(v_1=ce_1\), and \(a_1=0\).

Starting at \(x_0=e_1\), block \(i\) begins at normalized coordinates
\(((x_i-\ell_i)/D_i,x_{i+1}/D_i)=(1,0)\). At every query of block \(i\), the
residual \(x-v_i\) has \((i+1)\)st coordinate at most
\(\ell_{i+1}+D_i\rho_i=\ell_{i+1}+D_{i+1}/b_i=\ell_{i+1}+D_{i+1}\delta_{i+1}\),
placing later blocks in their first zero rectangle in \eqref{sr:rectangles},
while earlier blocks \(j<i\) have their first coordinate frozen at
\(\ell_j+D_jU_j\) and their second residual coordinate at least
\(D_jY_j=\ell_{j+1}\), placing them in their second zero rectangle. During the
terminal gap \(T\), the gradient is \(v_{q+1}=ce_{q+1}\) and \(x_{q+1}-z\)
decreases from \(E\) to \(E-cT\ge c\), so all earlier blocks remain inactive.
Thus the interpolation condition \eqref{sr:interpolation} holds at every query
and at the terminal iterate, and Lemma~\ref{sr:conjugate} yields
\(f\in\mathcal F_{q+1}\) with terminal value
\begin{equation}
  f(x_N^s)=\frac{E^2}{2(1+2T)}
  =\frac1{2(1+2T)}\prod_{i=1}^q\left(\frac{b_i-1}{H_i}\right)^2,
  \label{sr:exact-value}
\end{equation}
where the damping factors \(1-\delta_{i+1}=1-1/b_i\) telescope with \(D_{q+1}\)
to produce the numerators \(b_i-1\).

For \(z_i=(a+S_i)/(b_i-1)\), choosing \(\epsilon_i=\min(\sqrt{z_i},1)\) satisfies
\(b_i\ge1+\epsilon_i^{-2}\) (since \(a\ge1\) and \(b_i>2\)) and gives
\(H_i/(b_i-1)\le\kappa(z_i)\le\kappa((a+S_i)/(b_i-a))\), which together with
\(2(1+2T)\le4(a+T)\) proves \eqref{sr:envelope}. Finally, all distinct nonzero
vertices among \(v_1,\ldots,v_{q+1}\) have nonpositive inner products:
\(\ip{v_i}{v_{i+1}}=-D_i\rho_iD_{i+1}\rho_{i+1}\epsilon_{i+1}<0\),
\(\ip{v_q}{v_{q+1}}=-D_q\rho_qc<0\), and \(\ip{v_i}{v_j}=0\) for \(|i-j|\ge2\).
Hence \(\ip{v_i}{v}\le\norm{v_i}^2\) for every \(v\in C\supseteq\nabla f(\R^{q+1})\),
establishing \eqref{sr:gradient-support}.
\end{proof}

\begin{lemma}[Running-maximum transfer to arbitrary real schedules]
\label{sr:record}
For any real schedule \(h=(h_1,\ldots,h_N)\in\R^N\), define the cumulative sums,
running maxima, record increments, and deficits by
\[
  H_t=\sum_{j=1}^t h_j,\qquad
  M_t=\max(0,H_1,\ldots,H_t),\qquad
  r_t=M_t-M_{t-1},\qquad
  \Delta_t=M_t-H_t.
\]
Then \(0\le r_t\le\max(h_t,0)\) for all \(1\le t\le N\). Moreover, if \(f\in\mathcal F_d\)
and the gradients queried along the trajectory of \(r=(r_1,\ldots,r_N)\) from
\(x_0\), including \(\nabla f(x_N^r)\), satisfy \eqref{sr:gradient-support},
then the trajectories of \(h\) and \(r\) from \(x_0\) satisfy
\[
  x_t^h=x_t^r+\Delta_t\nabla f(x_t^r),
  \qquad
  f(x_N^h)=f(x_N^r)+\Delta_N\norm{\nabla f(x_N^r)}^2\ge f(x_N^r).
\]
Consequently, \eqref{sr:envelope} applies to the record increments \(r\) of any
real schedule \(h\), and a witness for \(\eta r\) (\(0<\eta\le1\)) gives the
lower bound \(W_{N,d}(h)\ge\eta Q_a(I)\).
\end{lemma}

\begin{proof}
Since \(H_t=M_{t-1}-\Delta_{t-1}+h_t\le M_{t-1}+\max(h_t,0)\), we have
\(0\le r_t=M_t-M_{t-1}\le\max(h_t,0)\). If \(g=\nabla f(x)\) satisfies
\(\ip{g}{v}\le\norm g^2\) for all \(v\in\nabla f(\R^d)\), then for every
\(\Delta\ge0\), convexity and \(1\)-smoothness give
\(\ip{\nabla f(x+sg)-g}{g}=0\) for all \(s\in[0,\Delta]\), so
\(\nabla f(x+\Delta g)=g\) and \(f(x+\Delta g)=f(x)+\Delta\norm g^2\). Induction
on \(t=0,\ldots,N\) then shows that \(x_t^h=x_t^r+\Delta_t\nabla f(x_t^r)\): when
\(H_t=M_t\) forms a new record, \(\Delta_t=0\) and \(x_t^h=x_t^r\); when
\(H_t<M_t\), \(r_t=0\) so \(x_t^r=x_{t-1}^r\) while \(\Delta_t=\Delta_{t-1}-h_t\).
The scaled assertion follows from \eqref{eq:scale}.
\end{proof}

\subsection{Suffix profiles and one-step deletion bounds}

For \(u,r>0\), define the Legendre-type transform of \(2k(z)=2\log\kappa(z)\):
\begin{equation}
  \gamma(u)=\sup_{z>0}\bigl\{2k(z)-uz\bigr\},
  \qquad
  g(r)=\frac12\gamma(2r)=\sup_{t>0}\bigl\{k(t/r)-t\bigr\}.
  \label{sr:gamma}
\end{equation}
Direct maximization shows that the supremum in \(\gamma(u)\) is attained at
\(z=2/u\) for \(0<u\le2\) and at \(z=2/(\sqrt{u^2-2u+9}+u-3)\in(0,1)\) for
\(u>2\), giving
\begin{equation}
  \gamma(u)=
  \begin{cases}
    \log16-2\log u-2, & 0<u\le2,\\
    \log z+2\log(1+z)-uz, & u>2.
  \end{cases}
  \label{sr:gamma-formula}
\end{equation}
Thus \(\gamma\) is convex and strictly decreasing on \((0,\infty)\), and testing
\(z=1/u\) with \(\kappa(z)\ge\sqrt z\) from \eqref{sr:elasticity} gives
\(\gamma(u)\ge-\log u-1\). In \(g(r)\), the maximizer
\(m(r)\) of \(t\mapsto k(t/r)-t\) is \(m(r)=1\) for \(0<r\le1\) and the unique
\(m\in(1/2,1)\) solving \(r=m(3-2m)/(2m-1)\) for \(r>1\).

\begin{lemma}[Suffix profiles]
\label{sr:suffix}
Let \(F(t)=\min_j a_j\kappa((t+C_j)/u_j)\) be a finite minimum with
\(a_j,u_j>0\), \(C_j\ge0\), and at least one shift \(C_j=0\). Then
\(\log F(t)-t\) is strictly concave on \((0,\infty)\) and attains its maximum
\(M\) at a unique point \(m\in(0,1]\), with
\begin{equation}
  M-\bigl(\log F(t)-t\bigr)\ge\frac38(m-t)_+^2
  \qquad(t>0).
  \label{sr:suffix-loss}
\end{equation}
Moreover, any upper bound on \(\kappa((m(u)+A)/u)/\kappa(m(u)/u)\) that holds
uniformly for all \(u>0\) also bounds \(F(m+A)/F(m)\).
\end{lemma}

\begin{proof}
Strict concavity of \(k\) implies strict concavity of \(\log F(t)-t\). The
branch with \(C_j=0\) forces \(\log F(t)-t\to-\infty\) as \(t\to0^+\), and
\(k'(z)\le1/z\) implies \(\frac d{dt}\log\kappa((t+C_j)/u_j)\le1/t\), so the
unique maximizer \(m\) satisfies \(m\le1\). For \(0<t<m\), any active branch has
right derivative at least \(1\) at \(x=t+C_j\), so \(x\le m(u_j)\). On the mixed
branch \(0<x/u_j<1\), the negative second derivative of \(k(x/u_j)\) is
\(1/(2x^2)+1/(u_j+x)^2\ge1-1/q+3/(4q^2)\ge3/4\) (where \(q=m(u_j)\in(1/2,1]\)),
and on the pure branch it is \(1/x^2\ge1>3/4\). Integrating this curvature bound
twice from \(m\) down to \(t\) gives \eqref{sr:suffix-loss}. Finally, choosing
an active branch at \(m\) with left derivative at most \(1\) gives
\(x=m+C_j\ge m(u_j)\), so concavity of \(k\) yields
\(F(m+A)/F(m)\le\kappa((x+A)/u_j)/\kappa(x/u_j)\le\kappa((m(u_j)+A)/u_j)/\kappa(m(u_j)/u_j)\).
\end{proof}

\begin{lemma}[Linear growth bounds for suffix profiles]
\label{sr:growth}
Every suffix profile \(F\) with maximizer \(m\) satisfies
\begin{equation}
  \frac{F(m+A)}{F(m)}\le\frac{19}{20}+\frac76 A
  \qquad(A\ge2/5).
  \label{sr:global-growth}
\end{equation}
Moreover, with \(R=69809/100000\), the ratio \(F(m+A)/F(m)\) is bounded by the
secant line \(a_g+b_gA\) interpolating either pair of endpoints
\begin{equation}
  (2/5,\ 17/12)\text{ and }(1+R,\ 2/R),
  \qquad\text{or}\qquad
  (11/10,\ 109423/50000)\text{ and }(1+R,\ 2/R),
  \label{sr:chord-endpoints}
\end{equation}
on the respective closed intervals \([2/5,1+R]\) and \([11/10,1+R]\).
\end{lemma}

\begin{proof}
By Lemma~\ref{sr:suffix}, it suffices to bound
\(G_u(A)=\kappa((m(u)+A)/u)/\kappa(m(u)/u)\) uniformly in \(u>0\). For
\(0<u\le1\), \(m(u)=1\) and \(G_u(A)=1+A\). For \(u>1\), write \(m=m(u)\in(1/2,1)\).
In the pure regime \(m+A\ge u\), \(G_u(A)=C(m)(m+A)\) where
\(C(m)=\sqrt{(2m-1)(3-2m)}/m\le2/\sqrt3<7/6\); in the mixed regime \(m+A<u\),
\(G_u(A)=\sqrt{1+A/m}(1+A-A/(2m))\), which is increasing in \(m\) up to the
junction \(m+A=u\). Thus for all \(u>0\),
\[
  G_u(A)\le M(A):=\max_{1/2\le m\le1}C(m)(m+A),
\]
which is convex in \(A\) with slope at most \(2/\sqrt3<7/6\).

To check \(M(A)\le U\) at each required point \((A,U)\), we verify that the
quartic \(P_{A,U}(m)=U^2m^2-(2m-1)(3-2m)(m+A)^2\) is positive on \([1/2,1]\). At
\(A=2/5\) and \(U=17/12\), for \(m\in[1/2,3/4]\) we have
\((2m-1)(3-2m)(m+2/5)^2/m^2\le529/300<(17/12)^2\), while on \([3/4,1]\) we have
\(P_{2/5,17/12}''\ge7009/1800\) and at \(m_0=23/25\),
\(P(m_0)-P'(m_0)^2/[2(7009/1800)]=120427647/136894531250>0\). Together with
slope \(7/6\), this proves \eqref{sr:global-growth}. For the other two endpoints
in \eqref{sr:chord-endpoints}, \(P_{A,U}'''(m)=96m+48(A-1)>0\) on \([1/2,1]\),
and exact rational evaluation in \path{supplement/joint-horizon-dimension}
confirms strong convexity and positivity:
\begin{center}
\begin{tabular}{@{}cccc@{}}
\toprule
\((A,U)\) & \(m_0\) & \(\inf P_{A,U}''\) & \(P_{A,U}(m_0)-P_{A,U}'(m_0)^2/(2\inf P_{A,U}'')\) \\
\midrule
\((1+R,\ 2/R)\) & \(821/1000\) & \(\ge19\) & \(>10^{-5}\) \\
\((11/10,\ 109423/50000)\) & \(849/1000\) & \(\ge4\) & \(>10^{-5}\) \\
\bottomrule
\end{tabular}
\end{center}
Convexity of \(M(A)\) then yields both chord bounds on their respective
intervals.
\end{proof}

For positive normalized gaps \(s_1,\ldots,s_q\) and checkpoint excesses
\(r_1,\ldots,r_q\), let \(C_q^{[\tau]}(s_1,\ldots,s_q)\) denote the minimum, over
all subsets \(I\subseteq\{1,\ldots,q\}\) that retain the last checkpoint \(q\),
of \(e^{\tau|I|/2}\) times the product of the kernel factors \(\kappa\) after
merging unselected checkpoints into their adjacent gaps. Conditioning on whether
the first checkpoint \(1\) is retained or deleted gives the exact dynamic
programming recursion
\begin{equation}
  C_q^{[\tau]}(s_1,s_2,\ldots)
  =\min\Bigl\{e^{\tau/2}\kappa(s_1/r_1)C_{q-1}^{[\tau]}(s_2,\ldots),\;
              C_{q-1}^{[\tau]}(s_1+r_1+s_2,\ldots)\Bigr\},
  \label{sr:recursion}
\end{equation}
and for fixed \(s_3,\ldots,s_q\), the function \(t\mapsto C_{q-1}^{[\tau]}(t,s_3,\ldots)\)
is a suffix profile in the sense of Lemma~\ref{sr:suffix}.

\begin{lemma}[One-step deletion test]
\label{sr:directed}
Let \(0<r\le1\) and \(c_L>0\), and suppose \(k(s/r)-s\) has maximum \(g(r)\) at
\(s=1\) with quadratic loss \(g(r)-(k(s/r)-s)\ge\frac12 c_L(1-s)_+^2\). Let \(F\)
be a suffix profile with maximizer \(m\) and maximum \(M\) of \(\log F(t)-t\).
For \(\tau,e(r)\ge0\), set \(v=\sqrt{(2/c_L+8/3)e(r)}\). If
\(F(m+A)/F(m)\le a_g+b_gA\) holds at \(A=1+r-v>0\) and
\begin{equation}
  \frac\tau2+\log\frac{2}{r\bigl[a_g+b_g(1+r-v)\bigr]}-v-e(r)\ge0,
  \label{sr:directed-test}
\end{equation}
then
\[
  \sup_{s,t>0}\Bigl[\min\bigl\{\tau/2+k(s/r)+\log F(t),\ \log F(s+r+t)\bigr\}-s-t\Bigr]
  \le g(r)+\frac\tau2+M-e(r).
\]
When \(e(r)=0\), the retained branch alone proves this inequality.
\end{lemma}

\begin{proof}
If the first (retained) branch in the minimum exceeds the right-hand side for
some \(s,t>0\), then the sum of its two suboptimality losses
\(\frac12 c_L(1-s)_+^2+\frac38(m-t)_+^2\) is strictly less than \(e(r)\). By the
Cauchy--Schwarz inequality, \((1-s)_++(m-t)_+<v\), so \(s+r+t>m+1+r-v=m+A\).
Since \(\log F(x)-x\) is decreasing for \(x\ge m\), the second (deleted) branch
satisfies
\[
  \log F(s+r+t)-s-t
  \le\log F(m+A)-(m+A)+r
  \le M+\log\bigl(a_g+b_g(1+r-v)\bigr)-1+v,
\]
which is at most \(g(r)+\tau/2+M-e(r)\) by \eqref{sr:directed-test} and
\(g(r)=\log(2/r)-1\).
\end{proof}

\subsection{The critical scalar line and deletion certificate}

Fix the rational parameters and piecewise-linear deletion loss
\begin{equation}
  \begin{gathered}
    R=\frac{69809}{100000},\qquad
    a=\frac{95703}{50000},\qquad
    b=\frac{103}{80},\qquad
    L(u)=a-bu,\\
    e(r)=
    \begin{cases}
      \bigl[\log(2/r)-1-a/2+br\bigr]_+, & r<R,\\
      0, & r\ge R.
    \end{cases}
  \end{gathered}
  \label{sr:critical-line}
\end{equation}

\begin{lemma}[Critical deletion inequality]
\label{sr:critical-deletion}
For every \(q\ge1\) and all \(r_1,\ldots,r_q\ge41/100\), the unweighted
recursion \eqref{sr:recursion} satisfies
\begin{equation}
  \sup_{s_1,\ldots,s_q>0}\left(\log C_q^{[0]}(s_1,\ldots,s_q)-\sum_{i=1}^q s_i\right)
  \le\sum_{i=1}^q g(r_i)-\sum_{i=1}^{q-1}e(r_i).
  \label{sr:critical-product}
\end{equation}
\end{lemma}

\begin{proof}
For \(r<R<\sqrt3/2\), the pre-maximum curvature of \(k(s/r)-s\) on \(0<s<1\) is
at least \(c_L=1\) (it is \(1/s^2\ge1\) on the pure branch \(s\ge r\) and at
least \(3/(4r^2)>1\) on the mixed branch \(s<r\)), so Lemma~\ref{sr:directed}
applies with \(v=\sqrt{14e(r)/3}\).

We verify \eqref{sr:directed-test} with \(\tau=0\) in two subintervals of
\([41/100,R]\):
\begin{enumerate}
\item \emph{The low range \(41/100\le r\le11/20\).}
  First consider the auxiliary loss \(k_0D_R(r)\), where \(k_0=7/4\) and
  \(D_R(r)=r/R-1-\log(r/R)\). Using the first chord in \eqref{sr:chord-endpoints}
  with \(c=b_gR/2=1213247/3115416\) and \(\delta=1-r/R\in[0,\delta_*]\)
  (\(\delta_*=28809/69809\)), the left-hand side of \eqref{sr:directed-test} is
  \(\delta-v-\log(1-c(R\delta+v))-(k_0-1)D_R\). Bounding
  \(D_R(\delta)/\delta^2\le Q(\delta):=\sum_{j=0}^{11}\delta^j/(j+2)+\delta^{12}/[14(1-\delta)]\)
  and partitioning \([0,\delta_*]\) into \(128\) equal rational subintervals
  \([l,h]\), the verifier confirms that on every subinterval
  \begin{equation}
    1-u_h+\sum_{j=1}^{12}\frac{c^j l^{j-1}(R+u_h)^j}{j}-(k_0-1)hQ(h)>\frac1{1000},
    \label{sr:low-cells}
  \end{equation}
  where \(u_h>{\sqrt{14k_0Q(h)/3}}\) is a dyadic rational upper bound. Next, at
  \(\rho_0=61/100\), the concave function \(\gamma(u)-2k_0D_R(u/2)\) has tangent
  line \(a_0-b_0u\) at \(u=2\rho_0\) with \(a_0=\log4-\frac72\log R+\frac32\log\rho_0\)
  and \(b_0=\frac7{4R}-\frac3{4\rho_0}\). Since \(b>b_0\) and
  \(a-a_0-\frac{11}{10}(b-b_0)>1/20000\), we have \(L(2r)\ge\gamma(2r)-2k_0D_R(r)\)
  and thus \(e(r)\le k_0D_R(r)\) on \([41/100,11/20]\).
\item \emph{The upper range \(11/20\le r<R\).}
  On \([r_s,R]\) (\(r_s=11/20\)), \(\log(2/r)-1-a/2+br\) is strictly decreasing
  and vanishes at a unique point \(r_z\in(r_s,R)\). On \([r_s,r_z)\), use the
  second chord in \eqref{sr:chord-endpoints}, which has
  \(a_g=197121741540463/208760324050000\), \(b_g=4722579586/4175206481\), and
  \(c_g=b_gR/2=2361289793/5980900000\). Since \(d(r)=\frac12(1-br)^2-e(r)\) has
  \(d'(r)=(1-br)^2/r\ge0\) and \(d(r_s)>1/2000\), \(v=\sqrt{14e(r)/3}\) satisfies
  \(v'<0\), \(v''\le0\), and \(1+r_s-v(r_s)>11/10\). Writing
  \(H=a_g+b_g(1+r-v)\in[109423/50000,2/R]\) and
  \(F(r)=\log(2/(rH))-v-e\), differentiation gives
  \begin{equation}
    F'=-b-\frac{b_g}{H}+\left(\frac{b_g}{H}-1\right)v',
    \qquad
    F''=\frac{b_g^2(1-v')^2}{H^2}+\left(\frac{b_g}{H}-1\right)v''\ge c_g^2.
    \label{sr:direct-curvature}
  \end{equation}
  At \(r_0=6207/10000\), interval arithmetic in
  \path{supplement/joint-horizon-dimension} verifies
  \(F(r_0)-F'(r_0)^2/(2c_g^2)>10^{-4}\), proving \(F\ge0\) on \([r_s,r_z)\) by
  strong convexity.
\end{enumerate}
For \(r\ge r_z\) (where \(e(r)=0\)), bounding the minimum in
\eqref{sr:recursion} by the retained branch alone and using
\(k(s/r)-s\le g(r)\) and \(\log F(t)-t\le M\) gives the one-step bound
\(g(r)+M\) for all \(r\ge r_z\), including \(r>1\). Inducting on \(q\) via
\eqref{sr:recursion} now yields \eqref{sr:critical-product}.
\end{proof}

Let \(U\) denote the upper root of \(L(U)=\gamma(U)\); interval arithmetic shows
that
\begin{equation}
  1.7974064665351477<U<1.7974064665351478,
  \qquad
  2R<U<2,\quad bU>2.
  \label{sr:join}
\end{equation}
Define the convex decreasing majorant \(\phi\) and endpoint charge \(E\) by
\begin{equation}
  \phi(u)=
  \begin{cases}
    a-bu, & u\le U,\\
    \gamma(u), & u\ge U,
  \end{cases}
  \qquad
  E(A)=\sup_{u\ge A}\bigl(\gamma(u)-\phi(u)\bigr)_+
      =
  \begin{cases}
    \max\{\gamma(A)-a+bA,0\}, & A<U,\\
    0, & A\ge U.
  \end{cases}
  \label{sr:phi}
\end{equation}
By concavity of \(L-\gamma\) on \([2R,U]\), \(\phi(u)\ge\gamma(u)-2e(u/2)\) for
all \(u\ge41/50\).

\subsection{Ordered-excess majorization and subset selection}

We now combine the deletion inequality with Ye and Liu's cutoff and weak
majorization argument~\cite[Section~3.1 and Lemma~3.1]{yl}.

\begin{proposition}[General subset-selection bound]
\label{sr:source}
Fix a nonnegative schedule \(s_1,\ldots,s_N\ge0\), an offset
\(a_{\rm off}\in\{1,2\}\), and a candidate set of steps exceeding \(2\). Arrange
the candidate excesses \(b_i-a_{\rm off}\) in nonincreasing order
\(B_1\ge\cdots\ge B_r\), and set
\[
  D_j=a_{\rm off}+\sum_{t=1}^N s_t-\sum_{i=1}^j B_i,
  \qquad
  q\in\argmin_{0\le j\le r}D_j(j+1)^\alpha.
\]
Suppose that for parameters \(\alpha,\mu>0\) and \(\tau\ge0\), the recursion
\eqref{sr:recursion} obeys
\[
  2\log C_q^{[\tau]}-2\sum_{i=1}^q s_i
  \le\sum_{i=1}^q\gamma(2r_i)+\tau q-2\sum_{i=1}^{q-1}e(r_i)
\]
for \(r_i\ge\mu\alpha/2\), and let \(\phi\) be convex and decreasing with
\(\phi(u)\ge\gamma(u)-2e(u/2)\) for \(u\ge\mu\alpha\),
\(\phi(u)=\gamma(u)\) for \(u\ge\mu\alpha2^{1+\alpha}\), and
\(E(A)=\sup_{u\ge A}(\gamma(u)-\phi(u))_+<\infty\). Define
\[
  J(\alpha,\mu)=\mu+\int_0^1\phi\bigl(\mu\alpha t^{-1-\alpha}\bigr)\,dt.
\]
If \(J(\alpha,\mu)\le-b_*\) with
\(0\le b_*\le1+\alpha+E(\mu\alpha)+\log\alpha\), then there exists a selected
subset \(I\) of at most \(q\) candidates satisfying both
\begin{align}
  e^{-\tau|I|}Q_{a_{\rm off}}(I)
  &\ge\frac{\exp\bigl(b_*(q+1)-\tau q\bigr)}
           {4\alpha\exp\bigl(1+\alpha+E(\mu\alpha)\bigr)D_q(q+1)^\alpha},
  \label{sr:source-row}\\
  a_{\rm off}+T_I
  &\le D_q\le D_r(r+1)^\alpha.
  \label{sr:same-terminal}
\end{align}
For the critical majorant \eqref{sr:phi} with \(\tau=0\), the deletion-domain
and omitted-cell conditions \(r_i\ge41/100\) and \(\phi(u)=\gamma(u)\) for
\(u\ge\mu\alpha2^{1+\alpha}\) hold whenever \(\alpha\ge1/2\) and
\(\mu\alpha\ge41/50\).
\end{proposition}

\begin{proof}
If \(q=0\), the empty subset \(I=\varnothing\) has \(Q_{a_{\rm off}}(\varnothing)=1/(4D_0)\)
and satisfies \eqref{sr:source-row}--\eqref{sr:same-terminal} by the upper bound
on \(b_*\). Suppose \(q\ge1\), and retain the \(q\) largest candidate excesses in
their temporal order. Write \(m=q+1\), \(D=D_q\), and define the normalized
variables
\[
  x_i=\frac{m(a_{\rm off}+S_i)}{D},\qquad
  w_i=\frac{m(b_i-a_{\rm off})}{D},\qquad
  \Delta=\frac{m(a_{\rm off}+T)}{D},\qquad
  \sum_{i=1}^q x_i+\Delta=m.
\]
Minimality of \(D_q(q+1)^\alpha\le D_j(j+1)^\alpha\) for \(0\le j<q\) implies
that the ordered weights \(w_1^\downarrow\ge\cdots\ge w_q^\downarrow\) satisfy
the lower-tail inequalities
\[
  \sum_{i=j+1}^q w_i^\downarrow
  \ge m\left[\left(\frac{m}{j+1}\right)^\alpha-1\right]
  =\sum_{i=j+1}^q\bar w_i,
  \qquad
  \bar w_i:=m\int_{i/m}^{(i+1)/m}\alpha t^{-1-\alpha}\,dt.
\]
In particular, \(w_q^\downarrow\ge\bar w_q\ge\alpha\). Because \(\phi\) is
convex and decreasing, weak majorization and Jensen's inequality on each cell
\([i/m,(i+1)/m]\) give
\begin{equation}
  \sum_{i=1}^q\phi(\mu w_i)
  \le\sum_{i=1}^q\phi(\mu\bar w_i)
  \le m\int_{1/m}^1\phi\bigl(\mu\alpha t^{-1-\alpha}\bigr)\,dt.
  \label{sr:majorization}
\end{equation}
Applying the deletion recursion to \(\frac12\mu x_i\) and \(\frac12\mu w_i\) and
bounding the missing \(q\)th deletion term by \(E(\mu w_q)\le E(\mu\alpha)\)
gives
\[
  2\log C_q^{[\tau]}
  \le\mu(m-\Delta)+\sum_{i=1}^q\phi(\mu w_i)+\tau q+E(\mu\alpha).
\]
On the first cell \(t\in(0,1/m]\), we have
\(\mu\alpha t^{-1-\alpha}\ge\mu\alpha2^{1+\alpha}\), so
\(\phi=\gamma\ge-\log(\cdot)-1\) and
\[
  -m\int_0^{1/m}\phi\bigl(\mu\alpha t^{-1-\alpha}\bigr)\,dt
  \le(1+\alpha)\log m+\log(\mu\alpha)+2+\alpha.
\]
Combining this with \eqref{sr:majorization}, \(J(\alpha,\mu)\le-b_*\), and
\(e^{\mu\Delta}/\Delta\ge e\mu\) in \(a_{\rm off}+T=D\Delta/m\) yields a subset
\(I\) (retaining the \(q\)th cutoff checkpoint, so \(a_{\rm off}+T_I=a_{\rm off}+T\le D_q\))
satisfying \eqref{sr:source-row}--\eqref{sr:same-terminal}.
\end{proof}

\subsection{Critical exponent and full-dimensional lower bound}
\label{sr:critical-parameters}

For the critical majorant \(\phi\) in \eqref{sr:phi}, set
\begin{equation}
  A_\dagger=\frac{a}{1+b}=\frac{31901}{38125}>\frac56,
  \qquad
  G(\alpha)=J\bigl(\alpha,A_\dagger/\alpha\bigr).
  \label{sr:critical-def}
\end{equation}
Since \(\phi(A_\dagger)=A_\dagger\), integrating \(J(\alpha,\mu)\) by parts with
respect to \(t\) gives
\begin{equation}
  (1+\alpha)\mu J_\mu=J+A-\phi(A)\quad(A=\mu\alpha),
  \qquad
  \left(\frac\alpha{1+\alpha}G\right)'
  =\frac\alpha{1+\alpha}J_\alpha\bigl(\alpha,A_\dagger/\alpha\bigr)<0.
  \label{sr:critical-identity}
\end{equation}
In particular, at any zero of \(G(\alpha)\), the multiplier
\(\mu=A_\dagger/\alpha\) is the unique global minimizer of \(\mu\mapsto J(\alpha,\mu)\).

\begin{proposition}[Certified critical parameters]
\label{sr:arithmetic}
The function \(G(\alpha)\) has a unique root \(\alpha_\dagger\) in the interval
\begin{equation}
  0.5570593<\alpha_\dagger<0.5570595.
  \label{sr:alpha-bracket}
\end{equation}
At \(\alpha=\alpha_\dagger\) and \(\mu_\dagger=A_\dagger/\alpha_\dagger\),
\begin{equation}
  4.01664<B_\dagger:=-J_\alpha(\alpha_\dagger,\mu_\dagger)<4.01666,
  \qquad
  a_\dagger:=\frac{3+\alpha_\dagger}{B_\dagger}<\frac89.
  \label{sr:slope}
\end{equation}
Throughout \eqref{sr:alpha-bracket}, with \(\eta=E(A_\dagger)=\gamma(A_\dagger)-A_\dagger\),
\begin{equation}
  \eta<0.292307,\qquad
  E(5/6)<\log10-2,\qquad
  4\alpha e^{1+\alpha+\eta}<20,\qquad
  \frac{e^{-\eta}}{4}\left(\frac{1+\alpha}{2e\alpha}\right)^{1+\alpha}>\frac1{16}.
  \label{sr:constant-checks}
\end{equation}
\end{proposition}

\begin{proof}
For \(p=1+\alpha\) and \(0<A<U\le2\), changing variables via the mixed-branch
maximizer in \eqref{sr:gamma-formula} expresses
\(J_\gamma(\alpha,A/\alpha)=A/\alpha+\int_0^1\gamma(At^{-p})\,dt\) and the line
correction \(B(\alpha)=\int_0^1(\gamma-\phi)(At^{-p})\,dt\) as
\begin{equation}
  J_\gamma(\alpha,A/\alpha)=\frac A\alpha+\gamma(A)-2p+2pI(\alpha,A),
  \qquad
  B(\alpha)=\frac\beta\alpha(T-z)+(\beta+2p)(T-1)-2\log z,
  \label{sr:correction}
\end{equation}
where \(z=A/U\), \(T=z^{1/p}\), \(\beta=bU\), and
\[
  \ell(c)=\frac1p\log\frac{Ac^2(1+c^2)}{1+3c^2},
  \qquad
  I(\alpha,A)=\int_0^1\frac{2ce^{\ell(c)}}{(1+c^2)^2}\,dc,
  \qquad
  L_1(\alpha,A)=\int_0^1\frac{2ce^{\ell(c)}\ell(c)}{(1+c^2)^2}\,dc.
\]
Then \(G(\alpha)=J_\gamma(\alpha,A_\dagger/\alpha)-B(\alpha)\) and
\(-G'(\alpha)=A_\dagger/\alpha^2+2-2I+2L_1+B'(\alpha)\). The modules
\texttt{signed\_bounds.py} and \texttt{signed\_moments.py} in
\path{supplement/joint-horizon-dimension} enclose \(I\) and \(L_1\) in \(256\)-bit
ball arithmetic by splitting \([0,1]\) into \([0,\delta]\) (\(\delta=2^{-11}\),
bounded by analytic power tails) and \(2048\) midpoint panels on \([\delta,1]\)
(bounded by \(\text{width}^3/24\) times interval enclosures of the second
derivative), certifying
\[
  G(0.5570593)>5.23\times10^{-7},
  \qquad
  G(0.5570595)<-2.11\times10^{-7},
\]
along with \eqref{sr:slope} and \eqref{sr:constant-checks}.
\end{proof}

\begin{theorem}[Full-dimensional lower bound for real schedules]
\label{sr:full}
For every horizon \(N\ge1\),
\begin{equation}
  V^\R_{N,N+1}\ge\frac1{16(N+1)^{1.5570595}}.
  \label{sr:full-bound}
\end{equation}
The same bound holds with the exact exponent \(p_\dagger=1+\alpha_\dagger\).
\end{theorem}

\begin{proof}
Apply Proposition~\ref{sr:source} to the record increments \(r(h)\) with offset
\(a_{\rm off}=1\), \(\alpha=\alpha_\dagger\), \(\mu=A_\dagger/\alpha_\dagger\),
\(\tau=b_*=0\), and all steps \(r_t>2\) as candidates. If there are \(r\le N\)
such candidates, each candidate \(b_i\) contributes \(b_i-(b_i-1)=1\) to \(D_r\)
and each of the \(N-r\) non-candidate steps satisfies \(r_t\le2\), so with
\(H=N+1\) we have \(D_r\le1+r+2(N-r)=2H-(r+1)\). The denominator in
\eqref{sr:source-row} is therefore bounded above by
\[
  4\alpha_\dagger e^{1+\alpha_\dagger+\eta}\max_{0<m\le H}(2H-m)m^{\alpha_\dagger}
  =4e^\eta\left(\frac{2e\alpha_\dagger}{1+\alpha_\dagger}\right)^{1+\alpha_\dagger}H^{1+\alpha_\dagger}
  <16(N+1)^{p_\dagger}
\]
by \eqref{sr:constant-checks}. Lemmas~\ref{sr:witness} and~\ref{sr:record} then
give \(W_{N,N+1}(h)\ge[16(N+1)^{p_\dagger}]^{-1}\).
\end{proof}

\section{Joint dimension bounds for real schedules}
\label{sr:dimension}

We call a triple \((\alpha,\tau,C_0)\) \emph{admissible} if for every
nonnegative schedule \(s_1,\ldots,s_N\ge0\) and every prescribed list of
candidates \(b_1,\ldots,b_r>2\), there exists a subset \(I\) of those candidates
satisfying both
\begin{equation}
  e^{-\tau|I|}Q_2(I)\ge\frac1{C_0D_r(r+1)^\alpha},
  \qquad
  2+T_I\le D_r(r+1)^\alpha,
  \label{sr:row-definition}
\end{equation}
where \(D_r=2+\sum_{t=1}^N s_t-\sum_{i=1}^r(b_i-2)\) as in
Proposition~\ref{sr:source} with offset \(a_{\rm off}=2\).

\begin{theorem}[Finite checkpoint insertion for real schedules]
\label{sr:insertion}
Let \((\alpha,\tau,C_0)\) be admissible with \(0<\alpha<1\), \(\tau>0\), and
\(C_0\ge20\). Set \(p=1+\alpha\), \(\beta=1-\alpha\), and let \(u_\tau\) be the
unique root of \(\gamma(u_\tau)+\tau=u_\tau\). For integers \(N\ge k\ge2\) and
\(M\ge1\), put \(r_k=k^2/(k^2-2)\). If \(d\ge M+1\) and
\begin{equation}
  \tau(d-1)\ge\left(p+2+\frac\beta{2M}\right)\log k+u_\tau r_kM+\log\frac52,
  \label{sr:finite-condition}
\end{equation}
then
\begin{equation}
  V^\R_{N,d}\ge\frac{k^\beta}{20C_0(2N+1)^2}.
  \label{sr:finite-bound}
\end{equation}
\end{theorem}

\begin{proof}
Suppose \(h\in\R^N\) has \(w=W_{N,d}(h)<k^\beta/(20C_0K^2)\), and scale its
record increments by \(s_t=(k^2/K^2)r_t(h)\). Since \(r_t(h)\le\max(h_t,0)\),
Lemma~\ref{lem:cutoff} gives \(\sum_{j>k}s_j^\downarrow\le27k/64\). Take the
largest \(k\) steps of \(s\) exceeding \(2\) (or all such steps if fewer than
\(k\) exist) as the prescribed candidates. Their unallocated mass \(D_r\) is at
most \(2(k+1)+27k/64\le(283/64)k\), so for the full candidate list and every
temporal prefix of it,
\begin{equation}
  D_r(r+1)^\alpha\le10k^p=:D_*.
  \label{sr:prescribed-budget}
\end{equation}
By Lemma~\ref{lem:spectral} and \(e/\sqrt{10C_0}<1\),
\(\prod_{t=1}^N(1+s_t/k^2)\le eK\sqrt{2w}<k^{\beta/2}\). Setting
\(H=k^{2+\beta/(2M)}\ge4\), concavity of \(\log(1+x/k^2)\) on \([0,H]\) implies
that the exceptional set \(E=\{t:s_t>H\}\) of cardinality \(m=|E|\) and the
ordinary sum \(R_o=\sum_{t\notin E}s_t\) satisfy
\begin{equation}
  m\le M\le d-1,
  \qquad
  R_o+mH\le MH,
  \label{sr:ordinary-budget}
\end{equation}
and every \(t\in E\) belongs to the prescribed candidate list since
\(H\ge k^2>27k/64\).

Let \(I\) maximize \(e^{-\tau|I|}Q_2(I)\) over all subsets of the prescribed
candidates. If \(|I|\le d-1\), \eqref{sr:row-definition} and
Lemma~\ref{sr:record} immediately yield a contradiction. Otherwise \(|I|\ge d\);
let \(P\) be the longest prefix of \(I\) such that \(|P\cup E|=d-1\), write
\(r=|P|\) and \(j=|E\setminus P|=d-1-r\), and let \(v\) be the \((r+1)\)st
checkpoint of \(I\). Write \(x_P\) for the gap weight \(2+S\) immediately
preceding \(v\) in \(I\). Comparing \(P\) on the candidate prefix preceding \(v\)
against the admissible subset \(I_c\) from \eqref{sr:row-definition} on that
same prefix (which has terminal weight \(x_c=2+T_c\le D_*\)) and using
\eqref{sr:elasticity} gives
\[
  A(P)^2:=\prod_{i\in P}\kappa\left(\frac{2+S_i}{b_i-2}\right)^{-2}
  \ge\frac{4e^{\tau r}x_c}{C_0D_*}
     \left[\frac{\kappa(x_P/(v-2))}{\kappa(x_c/(v-2))}\right]^2
  \ge\frac{16e^{\tau r}}{C_0D_*^2}.
\]

Insert the \(j\) missing exceptional steps \(E\setminus P\) into \(P\). Their
preceding ordinary gap sums \(u_i\) and the final ordinary gap \(T\) satisfy
\(\sum_{i=1}^j u_i+T\le R_o\). By definition of \(u_\tau\) and \eqref{sr:gamma},
\(2\log\kappa(z)+\tau\le u_\tau(1+z)\) for all \(z>0\), and \(u_\tau>2/e\).
Hence
\[
  \tau j+2\sum_{i=1}^j\log\kappa\left(\frac{2+u_i}{v_i-2}\right)
  \le u_\tau\frac{jH+\sum_{i=1}^j u_i}{H-2}
  \le u_\tau\frac{MH-T}{H-2},
\]
and \((2+T)e^{-u_\tau T/(H-2)}\le2+(H-2)/(eu_\tau)\le H\). Therefore \(P'=P\cup E\)
has \(d-1\) checkpoints and satisfies
\[
  Q_2(P')\ge\frac{4e^{\tau(d-1)}}{C_0D_*^2H}\exp\left(-u_\tau\frac{MH}{H-2}\right)
  \ge\frac1{C_0D_*}
\]
by \eqref{sr:finite-condition}, contradicting \(w<k^\beta/(20C_0K^2)\) by
Lemma~\ref{sr:record}.
\end{proof}

\begin{theorem}[Joint superlogarithmic dimension bound for real schedules]
\label{sr:joint}
With \(p_\dagger,B_\dagger,a_\dagger\) as in
\eqref{sr:alpha-bracket}--\eqref{sr:slope}, there exist constants
\(C,C_d,N_0>0\) such that for all \(N\ge N_0\) and \(d\ge C_d\log N\), writing
\(L_N=\log N\),
\begin{equation}
  V^\R_{N,d}\ge\frac{N^{-p_\dagger}}{3600}
  \exp\left[-a_\dagger\frac{L_N^2}{d}
  -C\left(\frac{L_N^{3/2}}d+\frac{L_N^3}{d^2}\right)\right].
  \label{sr:joint-bound}
\end{equation}
\end{theorem}

\begin{proof}
For \(\alpha=\alpha_\dagger+\delta\) and \(\mu=A_\dagger/\alpha\) with
\(0\le\delta\le\delta_0\) small, Proposition~\ref{sr:source} and
Proposition~\ref{sr:arithmetic} supply admissible triples
\((\alpha,\tau,20)\) with \(\tau=B_\dagger\delta-K_0\delta^2\ge0\). Set \(k=N\)
and \(M=\lceil\sqrt{(1-\alpha_\dagger)L_N/(2A_0r_N)}\rceil\), where
\(\gamma(A_0)=A_0\) so \(u_\tau\le A_0+\tau\) by monotonicity of \(\gamma\).
Define
\[
  \begin{aligned}
    D&=d-1-r_NM,
    &\qquad
    Z&=B_\dagger D-\left(1-\frac1{2M}\right)L_N,\\
    G_0&=\left(3+\alpha_\dagger+\frac{1-\alpha_\dagger}{2M}\right)L_N+A_0r_NM+\log\frac52.
  \end{aligned}
\]
Using \(u_\tau\le A_0+\tau\), condition \eqref{sr:finite-condition} holds
whenever \(K_0D\delta^2-Z\delta+G_0\le0\). For \(C_d\) and \(N_0\) sufficiently
large and \(d\ge C_dL_N\), the smaller root
\(\delta=2G_0/(Z+\sqrt{Z^2-4K_0DG_0})\) is real, positive, and at most
\(\delta_0\). Writing \(X=L_N^2/d\), expanding this root gives
\(\delta L_N=a_\dagger X+O(X/\sqrt{L_N}+X^2/L_N)\), and substituting into
\eqref{sr:finite-bound} with \(2N+1\le3N\) yields \eqref{sr:joint-bound}.
\end{proof}

\subsection{Logarithmic and sublogarithmic dimension regimes for real schedules}

For \(\alpha\in[\alpha_\dagger,1]\), define the optimized slack
\begin{equation}
  \widehat b(\alpha)
  =-\min_{A\ge5/6}\left\{\frac A\alpha+\int_0^1\phi(At^{-1-\alpha})\,dt\right\}.
  \label{sr:optimized-slack}
\end{equation}
Strict convexity and coercivity ensure a unique minimizer \(A(\alpha)\), so
\(\widehat b\) is continuous and strictly increasing on \([\alpha_\dagger,1]\)
with \(\widehat b(\alpha_\dagger)=0\), and Proposition~\ref{sr:source} shows that
\((\alpha,\widehat b(\alpha),40)\) is admissible for every
\(\alpha\in[\alpha_\dagger,1]\).

\begin{theorem}[Variational exponent curve for logarithmic dimensions]
\label{sr:variational}
For \(c>0\), define
\begin{equation}
  \mathcal E(c)=2-\max_{\alpha\in[\alpha_\dagger,1]}
  (1-\alpha)\min\left\{1,\frac{c\widehat b(\alpha)}{3+\alpha}\right\}.
  \label{sr:variational-curve}
\end{equation}
If \(d_N/\log N\to c>0\), then
\(\limsup_{N\to\infty}[-\log V^\R_{N,d_N}]/\log N\le\mathcal E(c)\), and as
\(c\to\infty\),
\begin{equation}
  \mathcal E(c)=p_\dagger+\frac{a_\dagger}{c}+O(c^{-2}).
  \label{sr:large-c}
\end{equation}
\end{theorem}

\begin{proof}
Applying Theorem~\ref{sr:insertion} with \((\alpha,\widehat b(\alpha),40)\),
\(M=\lfloor(\log N)^{1/3}\rfloor\), and \(\log k/\log N\) approaching
\(\min\{1,c\widehat b(\alpha)/(3+\alpha)\}\) from below yields
\eqref{sr:variational-curve}, and expanding the unique balance point
\(c\widehat b(\alpha)=3+\alpha\) around \(\alpha=\alpha_\dagger\) using
\(\widehat b(\alpha_\dagger+\delta)=B_\dagger\delta+O(\delta^2)\) gives
\eqref{sr:large-c}.
\end{proof}

To obtain a larger certified slope in the sublogarithmic regime \(d=o(\log N)\),
we use the weighted recursion \eqref{sr:recursion} with \(\tau>0\) at the
parameters
\begin{equation}
  \begin{gathered}
    \beta_w=\frac{5271}{5000},\qquad
    \tau_w=\frac{30069}{40000},\qquad
    \alpha_w=\frac{19}{25},\qquad
    \mu_w=\frac{287783}{200000},\\
    \phi_w(u)=
    \begin{cases}
      \log4-2+\beta_w(2-u), & u\le2,\\
      \gamma(u), & u\ge2.
    \end{cases}
  \end{gathered}
  \label{sr:weighted-parameters}
\end{equation}

\begin{proposition}[Weighted selection certificate]
\label{sr:weighted}
The triple \((\alpha_w,\tau_w,20)\) is admissible.
\end{proposition}

\begin{proof}
Set \(R_w=9/10\) and \(e_0(r)=\beta_w(r-1)-\log r\). On \([1/2,R_w]\), \(e_0\)
is strictly decreasing with \(e_0(1/2)>0\) and \(e_0(R_w)<0\), so it has a
unique zero \(r_w\in(41/50,R_w)\). Take \(e(r)=(e_0(r))_+\) for \(r<R_w\) and
\(0\) for \(r\ge R_w\). Then \(\phi_w\) is convex, decreasing, and majorizes
\(\gamma(2r)-2e(r)\) for all \(r\ge1/2\). Where \(e(r)=0\) (namely for all
\(r\ge r_w\), including \(r>1\)), bounding the minimum in \eqref{sr:recursion}
by the retained branch alone and using \(k(s/r)-s\le g(r)\) gives the one-step
bound \(g(r)+\tau_w/2+M\) directly. On the active interval \([1/2,r_w)\) where
\(e(r)=e_0(r)>0\), the pre-maximum curvature of \(k(s/r)-s\) is at least
\(3/(4R_w^2)\), so Lemma~\ref{sr:directed} applies with
\(v=\sqrt{(362/75)e_0(r)}\) and the global growth line
\(H=19/20+(7/6)(1+r-v)\) from \eqref{sr:global-growth}. The interval verifier in
\path{supplement/joint-horizon-dimension} encloses
\(F(r)=\tau_w/2+\log(2/(rH))-v-e_0(r)\) across \(2048\) equal cells on
\([1/2,41/50]\) and verifies strong convexity \(F''\ge49/361\) and positivity at
\(r_0=1751/2000\) on \([41/50,r_w)\).

Define \(E_w(A)=\sup_{u\ge A}(\gamma(u)-\phi_w(u))_+\) and
\(J_w(\alpha,\mu)=\mu+\int_0^1\phi_w(\mu\alpha t^{-1-\alpha})\,dt\). At
\(A=\mu_w\alpha_w\in(1,2)\), we have \(E_w(A)=\max\{\gamma(A)-\phi_w(A),0\}\),
and the verifier certifies \(J_w(\alpha_w,\mu_w)<-\tau_w\),
\(4\alpha_w\exp(1+\alpha_w+E_w(A)-\tau_w)<20\), and
\(\tau_w<1+\alpha_w+E_w(A)+\log\alpha_w\), so Proposition~\ref{sr:source} with
\(b_*=\tau=\tau_w\) proves admissibility.
\end{proof}

\begin{corollary}[Sublogarithmic dimension gain for real schedules]
\label{sr:sublog}
If \(d_N\to\infty\) with \(d_N=o(\log N)\), then
\begin{equation}
  \log\bigl(N^2V^\R_{N,d_N}\bigr)
  \ge\frac{90207}{1880000}d_N-O(\sqrt{d_N}).
  \label{sr:sublog-bound}
\end{equation}
\end{corollary}

\begin{proof}
Apply Theorem~\ref{sr:insertion} with the admissible triple
\((\alpha_w,\tau_w,20)\), \(M=\Theta(\sqrt{d_N})\), and
\(\log k=\frac{\tau_w}{3+\alpha_w}d_N-C\sqrt{d_N}\); the leading coefficient is
\((1-\alpha_w)\tau_w/(3+\alpha_w)=90207/1880000\).
\end{proof}
