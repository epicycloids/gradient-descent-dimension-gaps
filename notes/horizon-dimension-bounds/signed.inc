\section{Real schedules: construction and selection}\label{sr:section}

We use the increasing kernel
\begin{equation}
 \kappa(z)=\begin{cases}\sqrt z(1+z),&0<z\le1,\\2z,&z\ge1,\end{cases}
 \qquad k(z)=\log\kappa(z).
 \label{sr:kernel}
\end{equation}
Its logarithm is strictly concave, and
$1/2\le z\kappa'(z)/\kappa(z)\le1$. In particular,
\begin{equation}
 \kappa(y)/\kappa(x)\ge y/x\quad(0<y\le x),\qquad
 \kappa(z)\ge\sqrt z.
 \label{sr:elasticity}
\end{equation}

\subsection{A smooth interpolant for every selected subset}

We record a finite conjugate construction based on the smooth convex
interpolation framework of Taylor--Hendrickx--Glineur
\cite[Sections~2.3--2.5]{thg}, in a form that also controls the gradient range.

\begin{lemma}[Finite conjugate interpolation]\label{sr:conjugate}
Let $v_0=0,v_1,\ldots,v_m$ be vectors, and let
$a_0=0,a_1,\ldots,a_m\ge0$. On $C=\operatorname{conv}\{v_j\}$ put
\[
 \begin{aligned}
 q(v)&=\min\left\{\sum_j\lambda_j a_j:
 \lambda_j\ge0,\ \sum_j\lambda_j=1,\ \sum_j\lambda_jv_j=v\right\},
 \\
 f(x)&=\max_{v\in C}\{\langle x,v\rangle-\norm v^2/2-q(v)\}.
 \end{aligned}
\]
Then $f$ is convex and $1$-smooth, $f(0)=\min f=0$, and its gradient
range is contained in $C$. If
\begin{equation}
 a_j\ge a_i+\langle x-v_i,v_j-v_i\rangle\qquad(0\le j\le m),
 \label{sr:interpolation}
\end{equation}
then $\nabla f(x)=v_i$ and
$f(x)=\langle x,v_i\rangle-\norm{v_i}^2/2-a_i$.
\end{lemma}
\begin{proof}
The affine function in \eqref{sr:interpolation} lies below every
specified height and hence below their lower convex envelope. At $v_i$
it equals $a_i$, proving $q(v_i)=a_i$ and $x-v_i\in\partial q(v_i)$.
The function $q+\norm{\cdot}^2/2$, extended by $+\infty$ off $C$, is
$1$-strongly convex. Its conjugate is differentiable with
$1$-Lipschitz gradient, and the displayed subgradient condition
identifies the maximizer. Nonnegativity of $q$ and the vertex $0$
give the assertions at the origin.
\end{proof}

The next construction follows the selected-block geometry of
Ma--Chen~\cite[Theorem~4.1]{mc} and Ye--Liu~\cite[Appendix~A]{yl}.
We assemble the translated local blocks in one conjugate interpolant,
with damping factors that give the numerator $b_i-1$.

\begin{lemma}[An interpolant for a selected subset]\label{sr:witness}
Let $s_1,\ldots,s_N\ge0$. Select any checkpoints $b_1,\ldots,b_q>2$
in their temporal order, with intervening unselected masses
$S_1,\ldots,S_q$ and final mass $T$. For every offset $a\ge1$ there
is a convex $1$-smooth function in $q+1$ coordinates, with minimizer
$0$ and initial point of norm $1$, whose terminal value is at least
\begin{equation}
 Q_a(I)=\frac1{4(a+T)}
 \prod_{i\in I}\kappa\left(\frac{a+S_i}{b_i-a}\right)^{-2},
 \label{sr:envelope}
\end{equation}
provided $b_i>a$. Every queried gradient $g$, including the terminal
gradient, satisfies
\begin{equation}
 \langle g,v\rangle\le\norm g^2
 \qquad\text{for every }v\in\nabla f(\R^{q+1}).
 \label{sr:gradient-support}
\end{equation}
\end{lemma}
\begin{proof}
For one block choose $\epsilon>0$ with $b\ge1+\epsilon^{-2}$, and set
\[
 g=(\epsilon,-1),\quad
 H=\max\{\epsilon(S+b),(\epsilon+\epsilon^{-1})(S+1)\}.
\]
For $0\le\delta<1$ put
\[
 \rho=(1-\delta)/H,\quad z_0=(1,0)-\rho(1+S)g,
 \quad U=1-\rho\epsilon(S+b),\quad Y=\rho S.
\]
The conjugate of the quadratic on the segment $[0,\rho g]$, with
linear height $z_0\cdot v$, has gradient $\rho g$ along the entire
gap path $(1,0)-\rho u g$, $0\le u\le S$. After the checkpoint its
point is $(U,Y+\rho b)$. It vanishes on both rectangles
\begin{equation}
 \{z_1\le\delta,z_2\ge0\},\qquad
 \{z_1\le U,z_2\ge Y\}.
 \label{sr:rectangles}
\end{equation}
Indeed $z_0\cdot g\ge\epsilon\delta$, and
$((U,Y)-z_0)\cdot g=\rho((1-b)\epsilon^2+1)\le0$.
Also $U\ge\delta$. At every active query the residual $z-\rho g$
has first coordinate at least $\delta$, second coordinate at most
$Y+\rho$, and
$(z-z_0-\rho g)\cdot\rho g\ge0$.

For the successive blocks take $\delta_1=0$,
$\delta_i=1/b_{i-1}$ for $i>1$, and define
\[
 D_1=1,\quad \ell_1=0,\qquad
 D_{i+1}=D_i\rho_i b_i,\quad \ell_{i+1}=D_iY_i.
\]
Embed the block gradient as
$v_i=D_i\rho_i(\epsilon_i e_i-e_{i+1})$, with height
\[
 a_i=(\ell_i e_i+D_i z_{0,i})\cdot v_i.
\]
Here $z_{0,i}$ is embedded in coordinates $i,i+1$.
These heights are nonnegative by the first rectangle. Block $i$
starts at normalized coordinates $((x_i-\ell_i)/D_i,x_{i+1}/D_i)
=(1,0)$. Earlier first coordinates are frozen at their post-checkpoint
values; more distant future coordinates are zero.

We check \eqref{sr:interpolation} at an active query. The own-vertex
comparison with zero is the nonnegative local residual just proved.
Every other vertex is inactive at the residual $x-v_i$. For the next
block its first residual coordinate is at most
$\ell_{i+1}+D_i\rho_i=\ell_{i+1}+D_{i+1}/b_i$, the boundary of its
first rectangle. For the previous block its first coordinate is frozen
and its second residual coordinate is at least $\ell_i$, placing it
in its second rectangle. More distant blocks are in the corresponding
zero rectangles as well. Inactivity says
$a_j\ge(x-v_i)\cdot v_j$, while the own comparison says
$(x-v_i)\cdot v_i-a_i\ge0$; together they imply
\eqref{sr:interpolation}.

Write $D=D_{q+1}$ and $\ell=\ell_{q+1}$. If $q>0$, add a terminal
vertex $c e_{q+1}$ of height $zc$, where
\[
 z=\ell+D/b_q,\quad E=D(1-1/b_q),\quad c=E/(1+2T).
\]
For $q=0$ use $z=0,E=1,c=(1+2T)^{-1}$. At queries of the last
block the terminal residual coordinate is at most $z$. During the
terminal gap the gradient is $c e_{q+1}$; previous blocks are inactive
because $E-c(1+u)\ge0$ for $0\le u\le T$. Thus the same
interpolation inequalities hold at every query and at the terminal
point. Lemma~\ref{sr:conjugate} gives one global interpolant, with
terminal value
\begin{equation}
 \frac{E^2}{2(1+2T)}
 =\frac1{2(1+2T)}\prod_{i=1}^q\left(\frac{b_i-1}{H_i}\right)^2.
 \label{sr:exact-value}
\end{equation}
The damping factors telescope to the numerators $b_i-1$.

For $z_i=(a+S_i)/(b_i-1)$, choose $\epsilon_i=\sqrt{z_i}$ when
$z_i\le1$ and $\epsilon_i=1$ otherwise. Eligibility follows from
$a\ge1$ and $b_i>2$. Directly,
\[
 \frac{H_i}{b_i-1}\le
 \inf_{\epsilon>0}\max\{\epsilon(1+z_i),
                  (\epsilon+\epsilon^{-1})z_i\}=\kappa(z_i).
\]
Since $b_i-a\le b_i-1$ and $2(1+2T)\le4(a+T)$, this proves
\eqref{sr:envelope}. Finally, different embedded block gradients have
nonpositive inner products, and the terminal vertex has the same
property. Each vertex therefore satisfies
$v_i\cdot v\le\norm{v_i}^2$ on the whole gradient hull.
\end{proof}

The next lemma is Ye--Liu's running-maximum lifting argument
\cite[Lemma~D.1]{yl}, expressed under the gradient-support condition
needed for our interpolant.

\begin{lemma}[Transfer to real schedules]\label{sr:record}
For a real schedule $h$, set
\[
 H_t=\sum_{j\le t}h_j,\quad M_t=\max(0,H_1,\ldots,H_t),
 \quad r_t=M_t-M_{t-1},\quad \Delta_t=M_t-H_t.
\]
If the gradients queried by the schedule $r$, including its terminal
gradient, satisfy \eqref{sr:gradient-support}, then the trajectories
under $h$ and $r$, from the same initial point, satisfy
\[
 x_t^h=x_t^r+\Delta_t\nabla f(x_t^r),\qquad
 f(x_N^h)=f(x_N^r)+\Delta_N\norm{\nabla f(x_N^r)}^2.
\]
Consequently \eqref{sr:envelope} applies to the record increments of
every real schedule. A witness for $\eta r$, $0<\eta\le1$, gives
the lower bound $\eta Q_a$ for $h$.
\end{lemma}
\begin{proof}
If $g=\nabla f(x)$ and $g\cdot v\le\norm g^2$ for every gradient
$v$, convexity and integration of directional derivatives give
$f(x+t g)=f(x)+t\norm g^2$ and $\nabla f(x+t g)=g$ for $t\ge0$.
The stated identities follow by induction: at a new cumulative record
the trajectories meet, and otherwise the trajectory under $r$ stays fixed while
the deficit changes. For the scaled assertion apply the construction
to $\eta r$ and use the function $\eta f$, whose smoothness is at
most one.
\end{proof}

\subsection{Suffix minima and their scalar bounds}

For $u,r>0$ define
\begin{equation}
 \gamma(u)=\sup_{z>0}\{2k(z)-uz\},\qquad g(r)=\gamma(2r)/2.
 \label{sr:gamma}
\end{equation}
The maximizer is $2/u$ for $u\le2$, and for $u>2$ it is
$z=2/(\sqrt{u^2-2u+9}+u-3)$. Hence
\begin{equation}
 \gamma(u)=\begin{cases}\log16-2\log u-2,&u\le2,\\
 \log z+2\log(1+z)-uz,&u>2.
 \end{cases}
 \label{sr:gamma-formula}
\end{equation}
It is convex and strictly decreasing, with
$\gamma(u)\ge-\log u-1$. The maximizer of $k(t/r)-t$ is $1$
for $r\le1$. For $r>1$ it is the unique $m\in(1/2,1)$ satisfying
$r=m(3-2m)/(2m-1)$.

\begin{lemma}[Suffix profiles]\label{sr:suffix}
Let
$F(t)=\min_j a_j\kappa((t+C_j)/u_j)$, with a finite nonempty index
set, $a_j,u_j>0$, $C_j\ge0$, and at least one $C_j=0$.
Then $\log F(t)-t$ has a unique maximizer $m\in(0,1]$. If its
maximum is $M$, then
\begin{equation}
 M-\log F(t)+t\ge\frac38(m-t)_+^2.
 \label{sr:suffix-loss}
\end{equation}
Every bound on $\kappa((m(u)+A)/u)/\kappa(m(u)/u)$, uniform in
$u>0$, also bounds $F(m+A)/F(m)$.
\end{lemma}
\begin{proof}
A finite minimum of strictly concave functions is strictly concave.
The zero-shift branch makes $\log F(t)-t$ tend to $-\infty$ at zero;
the same holds at infinity. Each branch derivative is at most $1/t$,
so $m\le1$. Before the maximizer every active right derivative is
at least one. For an active branch this puts $x=t+C$ before its
single-factor maximizer. On the mixed branch the negative logarithmic
curvature is $1/(2x^2)+1/(u+x)^2$; at its maximizer $q\in(1/2,1)$
this equals $1-1/q+3/(4q^2)\ge3/4$. The pure branch and the case
$u\le1$ give the same lower bound. Concavity makes derivative jumps
at switches nonpositive. Integrating this curvature bound backwards
from $m$ proves \eqref{sr:suffix-loss}.

At $m$ choose an active branch with derivative at most one. Its
argument $x=m+C$ is at least its single-factor maximizer $m(u)$.
Concavity of $k$ yields
\[
 \frac{F(m+A)}{F(m)}\le
 \frac{\kappa((x+A)/u)}{\kappa(x/u)}\le
 \frac{\kappa((m(u)+A)/u)}{\kappa(m(u)/u)}.
\]
The arguments use one-sided derivatives and include switches of the
minimizing branch.
\end{proof}

\begin{lemma}[Growth bounds]\label{sr:growth}
For every suffix profile and $A\ge2/5$,
\begin{equation}
 F(m+A)/F(m)\le19/20+7A/6.
 \label{sr:global-growth}
\end{equation}
Put $R=69809/100000$. There are also the two chord bounds
\[
 F(m+A)/F(m)\le a_g+b_gA,
\]
obtained from the endpoints
\begin{equation}
 (2/5,17/12),\ (1+R,2/R),
 \qquad\text{or}\qquad
 (11/10,109423/50000),\ (1+R,2/R),
 \label{sr:chord-endpoints}
\end{equation}
on the respective closed intervals between those endpoints.
\end{lemma}
\begin{proof}
For $0<u\le1$ the normalized single-factor growth is $1+A$. For
$u>1$ write $m=m(u)$. After the mixed-to-pure junction it is
$C(m)(m+A)$, where
\[
 C(m)=\frac{\sqrt{(2m-1)(3-2m)}}m\le\frac2{\sqrt3}.
\]
Before the junction it is
$\sqrt{1+A/m}(1+A-A/(2m))$. At fixed $A$ this increases in $m$,
as differentiation with respect to $x=A/m$ gives the sign of
$A-3x/2<0$. The mixed expression therefore increases up to its
junction with the pure expression. Both are bounded by
\[
 M(A)=\max_{1/2\le m\le1}C(m)(m+A).
\]
The function $M$ is convex. The derivative of single-factor growth
in $A$ is at most $2/\sqrt3<7/6$: on a mixed segment its maximum
is at an endpoint, since $\kappa'$ first decreases and then increases;
the endpoint derivatives are $1$ and $C(m)$.

To bound $M(2/5)$ by $17/12$, for $m\le3/4$ its square is at most
$529/300<289/144$. For $m\ge3/4$ subtract its squared numerator
from $(17m/12)^2$, obtaining
\[
 P(m)=4m^4-\frac{24}5m^3-\frac{2711}{3600}m^2
                    +\frac{28}{25}m+\frac{12}{25}.
\]
Here $P''\ge7009/1800$, and at $m_0=23/25$,
\[
 P(m_0)-\frac{P'(m_0)^2}{2(7009/1800)}
 =\frac{120427647}{136894531250}>0.
\]
This proves \eqref{sr:global-growth}. For the other endpoints use
\[
 P_{A,U}(m)=U^2m^2-(2m-1)(3-2m)(m+A)^2.
\]
Its third derivative is $96m+48(A-1)$. The following exact rational
checks imply positivity on $[1/2,1]$ by strong convexity:
\begin{center}
\begin{tabular}{cccc}
$(A,U)$&$m_0$&lower bound on $P''$&
$P(m_0)-P'(m_0)^2/(2\inf P'')$\\\hline
$(1+R,2/R)$&$821/1000$&$19$&$>1/100000$\\
$(11/10,109423/50000)$&$849/1000$&$4$&$>1/100000$.
\end{tabular}
\end{center}
The arithmetic implementation accompanying the paper evaluates these
fractions exactly. Convexity of $M$ supplies both chords, and
Lemma~\ref{sr:suffix} transfers them to every suffix profile.
\end{proof}

For positive normalized gaps $s_i$ and checkpoint excesses $r_i$,
let $C_q^{[\tau]}$ be the minimum, over subsets containing $q$, of
$\exp(\tau|I|/2)$ times the product of the kernel factors after all
omitted checkpoints are merged into their gaps. For fixed future gaps
it is a suffix profile: if the first selected checkpoint is $j$, its
first factor has shift
$\sum_{i=2}^j s_i+\sum_{i=1}^{j-1}r_i\ge0$; choosing checkpoint $1$
gives shift zero. The exact recursion is
\begin{equation}
 C_q^{[\tau]}(s_1,s_2,\ldots)=
 \min\{e^{\tau/2}\kappa(s_1/r_1)C_{q-1}^{[\tau]}(s_2,\ldots),
 C_{q-1}^{[\tau]}(s_1+r_1+s_2,\ldots)\}.
 \label{sr:recursion}
\end{equation}
All future gaps in the two suffixes agree. The last checkpoint is
retained in both branches.

\begin{lemma}[Deletion test]\label{sr:directed}
Let $0<r\le1$ and $c_L>0$. Suppose $k(s/r)-s$ has maximum
$g(r)$ at $s=1$ and loss at least $c_L(1-s)_+^2/2$.
Let $F$ be a suffix profile, and let $m$ and $M$ be the maximizer and
maximum of $\log F(t)-t$. Let $\tau,e(r)\ge0$ and set
$v=\sqrt{(2/c_L+8/3)e(r)}$. If a valid suffix growth line is
$a_g+b_gA$ at $A=1+r-v>0$, and
\begin{equation}
 \tau/2+\log\frac2{r[a_g+b_g(1+r-v)]}-v-e(r)\ge0,
 \label{sr:directed-test}
\end{equation}
then
\[
 \begin{split}
 \sup_{s,t>0}\bigl[\min\{\tau/2+k(s/r)+\log F(t),
                     \log F(s+r+t)\}-s-t\bigr]\\
 \le g(r)+\tau/2+M-e(r).
 \end{split}
\]
For $e(r)=0$ the retained branch alone proves this conclusion.
\end{lemma}
\begin{proof}
If the retained branch exceeds the asserted bound, its two losses
sum to less than $e(r)$. Weighted Cauchy gives
$(1-s)_++(m-t)_+<v$. The deleted argument exceeds $m+1+r-v$.
Since $\log F(x)-x$ decreases after $m$, the deleted branch is at
most $M+\log(a_g+b_g(1+r-v))-1+v$ after subtracting $s+t$.
Comparison with $g(r)=\log(2/r)-1$ is \eqref{sr:directed-test}.
\end{proof}

\subsection{The critical scalar line}

Throughout this subsection set
\begin{equation}
 \begin{gathered}
 R=\frac{69809}{100000},\quad a=\frac{95703}{50000},\quad
 b=\frac{103}{80},\quad L(u)=a-bu,\\
 e(r)=\begin{cases}[\log(2/r)-1-a/2+br]_+,&r<R,\\0,&r\ge R.
 \end{cases}
 \end{gathered}
 \label{sr:critical-line}
\end{equation}

\begin{lemma}[Critical deletion inequality]\label{sr:critical-deletion}
The unweighted recursion satisfies
\begin{equation}
 \sup_{s_i>0}\left(\log C_q^{[0]}-\sum_i s_i\right)
 \le\sum_i g(r_i)-\sum_{i<q}e(r_i),\qquad r_i\ge41/100.
 \label{sr:critical-product}
\end{equation}
\end{lemma}
\begin{proof}
We first prove an auxiliary bound on the low range. Let
$D_R(r)=r/R-1-\log(r/R)$ for $r<R$ and zero otherwise, and
$k_0=7/4$. For $r<R<\sqrt3/2$ the left premaximum curvature is
at least one: it is at least $1$ on the pure branch and at least
$3/(4r^2)>1$ on the mixed branch. Thus Lemma~\ref{sr:directed}
uses $v=\sqrt{14k_0D_R(r)/3}$.

Use the first chord in \eqref{sr:chord-endpoints}, and write
$c=b_gR/2=1213247/3115416$, $\delta=1-r/R$.
The directed deficit for loss $k_0D_R$ is
\[
 \delta-v-\log(1-c(R\delta+v))-(k_0-1)D_R.
\]
Here $0\le\delta\le\delta_*=28809/69809$ when $r\ge41/100$.
The continuous quotient $q(\delta)=D_R/\delta^2$ is bounded by
\[
 Q(\delta)=\sum_{j=0}^{11}\frac{\delta^j}{j+2}
                  +\frac{\delta^{12}}{14(1-\delta)}.
\]
For rational $x>0$ define
$\operatorname{su}(x)=2^{-40}(1+\lfloor\sqrt{\lfloor2^{80}x\rfloor}\rfloor)
>\sqrt x$ and put $u_* =\operatorname{su}(14k_0Q(\delta_*)/3)$.
Exact fractions give
\[
 c\delta_*(R+u_*)<1-c,\qquad
 1+41/100-\delta_*u_*>2/5.
\]
The deficit divided by $\delta$ decreases in $u=v/\delta$ on this
rectangle. On each of the $128$ equal rational cells $[l,h]$ of
$[0,\delta_*]$, set $u_h=\operatorname{su}(14k_0Q(h)/3)$.
The positive logarithm series gives the uniform rational lower bound
\begin{equation}
 1-u_h+\sum_{j=1}^{12}\frac{c^j l^{j-1}(R+u_h)^j}{j}
                       -(k_0-1)hQ(h)>1/1000.
 \label{sr:low-cells}
\end{equation}
The certificate evaluates every fraction in \eqref{sr:low-cells};
at $l=0$ the $j=1$ term is interpreted as usual. This proves the
auxiliary deletion loss $k_0D_R$ on its entire stated domain.

Put $\rho_0=61/100$ and
\[
 a_0=\log4-\tfrac72\log R+\tfrac32\log\rho_0,
 \qquad b_0=\frac7{4R}-\frac3{4\rho_0}.
\]
The function $\gamma(u)-2k_0D_R(u/2)$ is concave below $2R$;
its tangent at $2\rho_0$ is $a_0-b_0u$. The exact checks
$b>b_0$ and $a-a_0-(11/10)(b-b_0)>1/20000$ prove that $L$
dominates this tangent for $41/100\le r\le11/20$.
Thus $e(r)\le k_0D_R(r)$ there.

For the remaining range set $r_s=11/20$. The signed expression in
\eqref{sr:critical-line} decreases on $[r_s,R]$, since $bR<1$,
and has a unique zero $r_z$ there. On $[r_s,r_z)$ write
$v=\sqrt{14e/3}$ and use the second chord in
\eqref{sr:chord-endpoints}. Its coefficients are
\[
 a_g=\frac{197121741540463}{208760324050000},\quad
 b_g=\frac{4722579586}{4175206481},\quad
 c_g=b_gR/2=\frac{2361289793}{5980900000}.
\]
For $d(r)=\tfrac12(1-br)^2-e(r)$, one has
$d'(r)=(1-br)^2/r\ge0$ and $d(r_s)>1/2000$.
It follows from $v^2=14e/3$ that $v'<0$ and $v''\le0$.
Moreover $1+r_s-v(r_s)>11/10$, so every growth argument is in
the new chord's interval. Put $H=a_g+b_g(1+r-v)$ and
$F=\log(2/(rH))-v-e$. Direct differentiation gives
\begin{equation}
 F'=-b-b_g/H+(b_g/H-1)v',\qquad
 F''=b_g^2(1-v')^2/H^2+(b_g/H-1)v''\ge c_g^2.
 \label{sr:direct-curvature}
\end{equation}
Here $b_g<109423/50000\le H\le2/R$. At $r_0=6207/10000$ the
interval certificate proves
$F(r_0)-F'(r_0)^2/(2c_g^2)>1/10000$.
Strong convexity proves the directed test over the whole active
interval. The zero-loss range uses retention alone.

Apply this one-step inequality with each fixed future gap before
taking its supremum. Induction in the exact recursion
\eqref{sr:recursion} proves \eqref{sr:critical-product}. The base
$q=1$ has no deletion loss, as displayed.
\end{proof}

Let $U$ be the upper solution of $L(U)=\gamma(U)$. It satisfies
\begin{equation}
 1.7974064665351477<U<1.7974064665351478,
 \qquad 2R<U<2,\quad bU>2.
 \label{sr:join}
\end{equation}
Define
\begin{equation}
 \phi(u)=\begin{cases}a-bu,&u\le U,\\\gamma(u),&u\ge U,
 \end{cases}\qquad
 E(A)=\sup_{u\ge A}(\gamma(u)-\phi(u))_+.
 \label{sr:phi}
\end{equation}
The upward derivative jump at $U$ makes $\phi$ convex and decreasing.
It majorizes $\gamma(u)-2e(u/2)$; on $[2R,U]$ this follows from
concavity of $L-\gamma$ and its endpoint values. Since $U<2$,
\begin{equation}
 E(A)=\begin{cases}\max\{\gamma(A)-a+bA,0\},&A<U,\\0,&A\ge U.
 \end{cases}
 \label{sr:charge}
\end{equation}
In particular $E$ is nonnegative and nonincreasing.

\subsection{Normalization and subset selection}

We adapt Ye--Liu's cutoff choice and convex majorization argument
\cite[Section~3.1 and Lemma~3.1]{yl} to the kernel and deletion bound above.
The following statement includes the empty selection and retains a bound
for the final gap.

\begin{proposition}[Subset-selection bound]\label{sr:source}
Fix a nonnegative schedule and a prescribed set of candidates exceeding
$2$. Use offset $a_{\rm off}=1$ or $2$ in \eqref{sr:envelope}.
For $\alpha,\mu>0$ and $\tau\ge0$, arrange the candidate excesses
$b_i-a_{\rm off}$ in
decreasing order $B_1\ge\cdots\ge B_r$, and put
\[
 D_j=a_{\rm off}+\sum_t s_t-\sum_{i=1}^jB_i,
 \qquad q\in\arg\min_{0\le j\le r}D_j(j+1)^\alpha.
\]
Suppose the weighted recursion obeys
\[
 2\log C_q^{[\tau]}-2\sum_i s_i
 \le\sum_i\gamma(2r_i)+\tau q-2\sum_{i<q}e(r_i),
\]
and $\phi$ is convex and decreasing with
$\phi(u)\ge\gamma(u)-2e(u/2)$. Put
$E(A)=\sup_{u\ge A}(\gamma(u)-\phi(u))_+$ and
\[
 J(\alpha,\mu)=\mu+\int_0^1\phi(\mu\alpha t^{-1-\alpha})\,dt.
\]
Assume the directed inequality holds for $r_i\ge\mu\alpha/2$,
$E(\mu\alpha)<\infty$, and $\phi(u)=\gamma(u)$ for
$u\ge\mu\alpha2^{1+\alpha}$. If
$J\le-b_*$, $b_*\ge0$, and
$b_*\le1+\alpha+E(\mu\alpha)+\log\alpha$, an actual subset $I$
with at most $q$ checkpoints satisfies
\begin{equation}
 e^{-\tau|I|}Q_{a_{\rm off}}(I)\ge
 \frac{\exp(b_*(q+1)-\tau q)}
 {4\alpha\exp(1+\alpha+E(\mu\alpha))D_q(q+1)^\alpha}.
 \label{sr:source-row}
\end{equation}
For $q>0$ it contains the last of the $q$ cutoff checkpoints, and
the same competitor satisfies
\begin{equation}
 a_{\rm off}+T_I\le D_q\le D_r(r+1)^\alpha.
 \label{sr:same-terminal}
\end{equation}
For the critical line the deletion inequality applies throughout the
required domain, and $\phi=\gamma$ above $\mu\alpha2^{1+\alpha}$, when
$\alpha\ge1/2$, $\mu\alpha\ge41/50$, and $\tau=0$.
\end{proposition}
\begin{proof}
Suppose first that $q\ge1$, and retain the $q$ largest excesses in
their temporal order. Write $m=q+1$, $D=D_q$, and normalize
\[
 x_i=\frac{m(a_{\rm off}+S_i)}D,\quad
 w_i=\frac{m(b_i-a_{\rm off})}D,\quad
 \Delta=\frac{m(a_{\rm off}+T)}D,\qquad \sum_i x_i+\Delta=m.
\]
The minimizing property of $q$, including comparison with $j=0$,
gives for $0\le j<q$
\[
 \sum_{i=j+1}^q w_i^\downarrow\ge
 m\left[\left(\frac m{j+1}\right)^\alpha-1\right].
\]
These are the lower-tail sums of
$\bar w_i=m\int_{i/m}^{(i+1)/m}\alpha t^{-1-\alpha}\,dt$,
$1\le i\le q$. In particular every $w_i\ge\alpha$.
Weak majorization for a convex decreasing function, followed by
Jensen on each cell, gives
\begin{equation}
 \sum_i\phi(\mu w_i)\le\sum_i\phi(\mu\bar w_i)
 \le m\int_{1/m}^1\phi(\mu\alpha t^{-1-\alpha})\,dt.
 \label{sr:majorization}
\end{equation}
For completeness, the majorization implication follows by expressing
a convex decreasing function on a compact interval containing the
weights as an affine decreasing function plus nonnegative multiples
of $(c-u)_+$, then using the lower-tail inequalities for each hinge.

Apply the directed recursion to gaps $\mu x_i/2$ and excesses
$\mu w_i/2$. The missing last subtraction is at most
$E(\mu w_q)\le E(\mu\alpha)$, so
\[
 2\log C_q^{[\tau]}\le
 \mu(m-\Delta)+\sum_i\phi(\mu w_i)+\tau q+E(\mu\alpha).
\]
The last checkpoint and its terminal mass have not changed.
On the omitted interval $0<t\le1/m$, the argument is at least
$\mu\alpha m^{1+\alpha}\ge\mu\alpha2^{1+\alpha}$, so
$\phi=\gamma$ by hypothesis. Using $\gamma(u)\ge-\log u-1$ gives,
with $p=1+\alpha$,
\[
 -m\int_0^{1/m}\gamma(\mu\alpha t^{-p})\,dt
 \le p\log m+\log(\mu\alpha)+p+1.
\]
Substitute \eqref{sr:majorization} and use
$e^{\mu\Delta}/\Delta\ge e\mu$ in the factor $1/(4T_a)$,
where $T_a=D\Delta/m$. This yields \eqref{sr:source-row}.
The identity for merged gaps is
$(a_{\rm off}+S_i)+(b_i-a_{\rm off})+(a_{\rm off}+S_{i+1})$;
hence the subset minimum is an actual schedule selection.

When $q=0$, the empty envelope is $1/(4D_0)$ and the stated empty
condition gives the same bound. Finally $a_{\rm off}+T_I\le D_q$,
and cutoff minimality gives
$D_q(q+1)^\alpha\le D_r(r+1)^\alpha$, proving
\eqref{sr:same-terminal}.
\end{proof}

For an unweighted recursion, $J\le-b_*$ and $|I|\le q$ imply
$e^{-b_*|I|}Q_{a_{\rm off}}(I)\ge
[C_0D_r(r+1)^\alpha]^{-1}$ whenever
$C_0\ge4\alpha\exp(1+\alpha+E(\mu\alpha))$.
The factor $e^{b_*(q+1)}$ therefore bounds the penalty
$e^{b_*|I|}$ for this subset.

\subsection{Critical parameter and full-dimensional bound}
\label{sr:critical-parameters}

For the line \eqref{sr:critical-line} put
\begin{equation}
 A_\dagger=\frac a{1+b}=\frac{31901}{38125},\qquad
 G(\alpha)=J(\alpha,A_\dagger/\alpha).
 \label{sr:critical-def}
\end{equation}
Thus $\phi(A_\dagger)=A_\dagger$ and $A_\dagger>5/6$.
Integration by parts gives
\begin{equation}
 p\mu J_\mu=J+A-\phi(A),\quad A=\mu\alpha,\qquad
 \left(\frac\alpha pG\right)'=\frac\alpha pJ_\alpha<0.
 \label{sr:critical-identity}
\end{equation}
The tail is logarithmic, so boundary terms at $t=0$ vanish and
the differentiated integrals are dominated by a constant times
$1+|\log t|$. Strict convexity in $\mu$ follows from the interval
near zero where both arguments lie in the strictly convex part of
$\gamma$. At a zero of $G$, \eqref{sr:critical-identity} gives
$J_\mu=0$.

\begin{proposition}[Scalar certificate]\label{sr:arithmetic}
There is a unique zero $\alpha_\dagger$ of $G$ in the interval
\begin{equation}
 0.5570593<\alpha_\dagger<0.5570595.
 \label{sr:alpha-bracket}
\end{equation}
At this zero, $\mu=A_\dagger/\alpha_\dagger$ is the unique minimizer
of $J(\alpha_\dagger,\mu)$. Also
\begin{equation}
 4.01664<B_\dagger:=-J_\alpha<4.01666,\qquad
 a_\dagger:=\frac{3+\alpha_\dagger}{B_\dagger}<\frac89.
 \label{sr:slope}
\end{equation}
The coefficient in \eqref{sr:source-row} is below $20$ on a neighborhood
of this point.
The full-dimensional prefactor with offset one is above $1/16$.
\end{proposition}
\begin{proof}
Here are the integrals and finite error bounds used in the certificate.
For $\alpha>0$, $p=1+\alpha$, and $0<A<2$, define
\[
 \ell(c)=\frac1p\log\frac{A c^2(1+c^2)}{1+3c^2},\quad
 I(\alpha,A)=\int_0^1\frac{2c e^{\ell(c)}}{(1+c^2)^2}\,dc,
 \quad L_1(\alpha,A)=\int_0^1\frac{2c e^{\ell(c)}\ell(c)}{(1+c^2)^2}\,dc.
\]
A change of variable using the mixed-branch maximizer in
\eqref{sr:gamma-formula} gives
\[
 J_\gamma(\alpha,A/\alpha)
 =A/\alpha+\gamma(A)-2p+2pI(\alpha,A).
\]
For $0<A<U\le2$ and a line joined to $\gamma$ at $U$, put
$z=A/U$, $T=z^{1/p}$, $\beta=bU$. Direct integration gives the
signed correction
\begin{equation}
 B(\alpha)=\int_0^1(\gamma-\phi)(At^{-p})\,dt
 =\frac\beta\alpha(T-z)+(\beta+2p)(T-1)-2\log z.
 \label{sr:correction}
\end{equation}
It includes the interval where $\phi>\gamma$.
Thus $G=J_\gamma-B$ and
$-G'=A/\alpha^2+2-2I+2L_1+B'$.

The accompanying programs \texttt{signed\_bounds.py} and
\texttt{signed\_moments.py} evaluate these formulas with $256$-bit
Arb arithmetic. On $[\delta,1]$, $\delta=1/2048$, they use $2048$
midpoint panels and bound the error on each panel by its width cubed
times the supremum of the absolute second derivative divided by $24$.
On $[0,\delta]$, writing $r=1/p$, the respective absolute tail bounds are
\[
 T_I=\frac{A^r\delta^{2r+2}}{r+1},\qquad
 T_L=T_Ir\left[-\log A-2\log\delta+
          \log(1+3\delta^2)+\frac1{r+1}\right].
\]
The integrand of $L_1$ is nonpositive. Differentiating the displayed
integrands supplies the second derivatives explicitly in the code.
All these calculations use outward interval bounds.

The results are
\[
 G(0.5570593)>5.23\,10^{-7},\qquad
 G(0.5570595)<-2.11\,10^{-7}.
\]
Three moment calls, the last over the whole alpha bracket, prove
\eqref{sr:slope}. They also prove, with
$\eta=E(A_\dagger)=\gamma(A_\dagger)-A_\dagger$,
\begin{equation}
 \eta<0.292307,\quad E(5/6)<\log10-2,\quad
 4\alpha e^{1+\alpha+\eta}<20,\quad
 \frac{e^{-\eta}}4
 \left(\frac{1+\alpha}{2e\alpha}\right)^{1+\alpha}>\frac1{16}
 \label{sr:constant-checks}
\end{equation}
throughout the bracket. The deletion-domain and $q=0$ conditions
hold there. Equation~\eqref{sr:critical-identity} proves uniqueness
and multiplier optimality. Formula~\eqref{sr:correction} also makes
$J$ twice continuously differentiable near the critical point.
\end{proof}

\begin{theorem}[Full dimension]\label{sr:full}
For every $N\ge1$,
\begin{equation}
 V^{\mathbb R}_{N,N+1}\ge
 \frac1{16(N+1)^{1.5570595}}.
 \label{sr:full-bound}
\end{equation}
The exact exponent $p_\dagger=1+\alpha_\dagger$ satisfies the
same bound with a prefactor greater than $1/16$.
\end{theorem}
\begin{proof}
Use the record increments and offset $a_{\rm off}=1$, taking every
step above $2$ as a candidate. If there are $r$ such steps and
$H=N+1$, then $D_r\le2H-(r+1)$. Proposition~\ref{sr:source} at
$\alpha=\alpha_\dagger$ and $J=0$
has denominator at most
\[
 4\alpha e^{1+\alpha+\eta}
 \max_{0<m\le H}(2H-m)m^\alpha.
\]
The maximum is at $m=2\alpha H/(1+\alpha)$ and gives the
prefactor in \eqref{sr:constant-checks}. Lemma~\ref{sr:witness}
uses at most $N+1$ coordinates, and Lemma~\ref{sr:record} gives
the real-step conclusion. Rounding the exponent upward proves
\eqref{sr:full-bound}.
\end{proof}

\section{Dimension bounds for real schedules}\label{sr:dimension}

Call $(\alpha,\tau,C_0)$ admissible if, for every nonnegative schedule
and every prescribed list of candidates exceeding $2$, some subset $I$
satisfies
\begin{equation}
 e^{-\tau|I|}Q_2(I)\ge\frac1{C_0D_r(r+1)^\alpha},\qquad
 2+T_I\le D_r(r+1)^\alpha.
 \label{sr:row-definition}
\end{equation}
Here $D_r$ and $r$ are as in Proposition~\ref{sr:source}, with offset $2$.
Both inequalities must hold for the same subset.

\begin{theorem}[Finite insertion bound]\label{sr:insertion}
Let $(\alpha,\tau,C_0)$ be admissible, where
$0<\alpha<1$, $\tau>0$, and $C_0\ge20$. Put
$p=1+\alpha$, $\beta=1-\alpha$, and let $u_\tau$ solve
$\gamma(u_\tau)+\tau=u_\tau$. For integers $N\ge k\ge2$, $M\ge1$,
set $r_k=k^2/(k^2-2)$. If $d\ge M+1$ and
\begin{equation}
 \tau(d-1)\ge
 \left(p+2+\frac\beta{2M}\right)\log k
             +u_\tau r_kM+\log(5/2),
 \label{sr:finite-condition}
\end{equation}
then
\begin{equation}
 V^{\mathbb R}_{N,d}\ge\frac{k^\beta}{20C_0(2N+1)^2}.
 \label{sr:finite-bound}
\end{equation}
\end{theorem}
\begin{proof}
Write $K=2N+1$. Suppose a schedule has worst case
$w<k^\beta/(20C_0K^2)$, and put $s=(k^2/K^2)r(h)$.
Lemma~\ref{lem:cutoff} gives
$\sum_{j>k}s_j^\downarrow\le27k/64$. Choose the largest $k$
steps of $s$ above $2$, or all such steps if fewer exist, as candidates.
Their residual mass is at most
$2(k+1)+27k/64\le(283/64)k$, so $D_r(r+1)^\alpha$ is at most
\begin{equation}
 D_*:=10k^p.
 \label{sr:prescribed-budget}
\end{equation}
The same bound applies to every original temporal prefix of the list:
both its residual mass and its candidate count can only decrease.

By Lemma~\ref{lem:spectral} and $r_t(h)\le\max(h_t,0)$,
\[
 \prod_t(1+s_t/k^2)\le eK\sqrt{2w}<k^{\beta/2},
\]
where $e/\sqrt{10C_0}<1$. Set $H=k^{2+\beta/(2M)}\ge4$.
Concavity of $\log(1+x/k^2)$ on $[0,H]$ gives
$\min(x,H)\le H\log(1+x/k^2)/\log(1+H/k^2)$.
Thus, with $E=\{t:s_t>H\}$, $m=|E|$, and ordinary mass
$R_o=\sum_{t\notin E}s_t$,
\begin{equation}
 m\le M,\qquad R_o+mH\le MH.
 \label{sr:ordinary-budget}
\end{equation}
Every step in $E$ is a prescribed candidate: its size exceeds $2$
and the total mass $27k/64$ outside the largest $k$ steps.

Choose $I$ maximizing $e^{-\tau|I|}Q_2(I)$ over all subsets of
the prescribed list. If $|I|\le d-1$, \eqref{sr:row-definition}
already gives a witness in at most $d$ coordinates. Otherwise $|I|\ge d$. Let $P$ be
the largest actual prefix of $I$ for which $|P\cup E|=d-1$.
It exists because the cardinality starts at $m\le d-1$, increases
by zero or one, and ends at least $d$. Write $r=|P|$ and
$j=|E\setminus P|=d-1-r$. There is a next selected checkpoint $v$.

Let $A(P)$ denote the product of the inverse kernel factors in $P$,
and let $x_P$ be its gap weight before $v$. Choose a subset $I_c$
satisfying \eqref{sr:row-definition} on the same temporal prefix, with terminal
weight $x_c=2+T_c\le D_*$. Prefix optimality gives
\[
 A(P)^2\ge\frac{4e^{\tau r}x_c}{C_0D_*}
 \left[\frac{\kappa(x_P/(v-2))}{\kappa(x_c/(v-2))}\right]^2
 \ge\frac{16e^{\tau r}}{C_0D_*^2}.
\]
The last step uses \eqref{sr:elasticity} and $x_P,x_c\ge2$; it
also covers the empty prefix.

Insert the $j$ missing exceptional steps in chronological order.
Their preceding unselected gaps have ordinary masses $u_i$. These
gaps are disjoint, and the final terminal gap of mass $T$ lies after
them, so $\sum_i u_i+T\le R_o$. Old inverse kernel factors increase
under insertion: if a gap $S$ is split into $S_1,v,S_2$, its new
preceding mass is $S_2\le S$, and newly selected steps also shorten
later gaps.

By definition of $u_\tau$,
$2\log\kappa(z)+\tau\le u_\tau(1+z)$.
Also $u_\tau>A_0>2/e$, where $\gamma(A_0)=A_0$:
$\gamma(2/e)=\log4>2/e$. Therefore
\begin{align*}
 \tau j+2\sum_i\log\kappa\left(\frac{2+u_i}{v_i-2}\right)
 &\le u_\tau\frac{jH+\sum_i u_i}{H-2}
 \le u_\tau\frac{MH-T}{H-2},\\
 (2+T)e^{-u_\tau T/(H-2)}
 &\le2+\frac{H-2}{eu_\tau}\le H.
\end{align*}
Thus the final set $P'=P\cup E$, which has $d-1$ checkpoints,
satisfies
\[
 Q_2(P')\ge\frac{4e^{\tau(d-1)}}{C_0D_*^2H}
              \exp\left(-u_\tau\frac{MH}{H-2}\right).
\]
Condition \eqref{sr:finite-condition}, together with
$H/(H-2)\le r_k$, makes this at least $1/(C_0D_*)$.
Scaling by $k^2/K^2$ as in Lemma~\ref{sr:record} contradicts the
assumed value of $w$. This proves \eqref{sr:finite-bound}.
\end{proof}

\begin{theorem}[Joint horizon--dimension bound]\label{sr:joint}
Let $p_\dagger,B_\dagger,a_\dagger$ be defined in
\eqref{sr:alpha-bracket}--\eqref{sr:slope}. There are constants
$C,C_d,N_0>0$ such that, with $L_N=\log N$,
\begin{equation}
 V^{\mathbb R}_{N,d}\ge\frac{N^{-p_\dagger}}{3600}
 \exp\left[-a_\dagger\frac{L_N^2}{d}
 -C\left(\frac{L_N^{3/2}}d+\frac{L_N^3}{d^2}\right)\right]
 \quad(N\ge N_0, d\ge C_dL_N).
 \label{sr:joint-bound}
\end{equation}
In particular, if $d_N/L_N^2\to c>0$, then
$\liminf N^{p_\dagger}V^{\mathbb R}_{N,d_N}
\ge e^{-a_\dagger/c}/3600$.
\end{theorem}
\begin{proof}
Near the critical zero, take $\alpha=\alpha_\dagger+\delta$ and
$\mu=A_\dagger/\alpha$. Smoothness and the strict constant checks
supply fixed $K_0,\delta_0>0$ and admissible parameters with $C_0=20$ and
$\tau=B_\dagger\delta-K_0\delta^2\ge0$ for
$0\le\delta\le\delta_0$. Set $k=N$ and choose
$M=\lceil\sqrt{(1-\alpha_\dagger)L_N/(2A_0r_N)}\rceil$.
The inequality $u_\tau\le A_0+\tau$ follows from monotonicity of
$\gamma$ and $\gamma(A_0)=A_0$. Put
\[
 \begin{aligned}
 D&=d-1-r_NM,\\
 G_0&=\left(3+\alpha_\dagger+\frac{1-\alpha_\dagger}{2M}\right)L_N
       +A_0r_NM+\log(5/2),\\
 Z&=B_\dagger D-\left(1-\frac1{2M}\right)L_N.
 \end{aligned}
\]
The smaller root
$\delta=2G_0/(Z+\sqrt{Z^2-4K_0DG_0})$ satisfies
\eqref{sr:finite-condition}. For sufficiently large fixed $C_d$
it is real, positive, and at most $\delta_0$ whenever $d\ge C_dL_N$.
Writing $X=L_N^2/d$, expansion of this root gives
\[
 \delta L_N=a_\dagger X+
 O\left(\frac X{\sqrt{L_N}}+\frac{X^2}{L_N}\right).
\]
Indeed $G_0=(3+\alpha_\dagger)L_N+O(\sqrt{L_N})$,
$D=d-O(\sqrt{L_N})$, and $Z=B_\dagger d-O(L_N+\sqrt{L_N})$;
the quadratic remainder contributes $O(L_N^3/d^2)$ after multiplying
by $L_N$. Theorem~\ref{sr:insertion} gives
$N^{1-\alpha_\dagger-\delta}/[400(2N+1)^2]$.
Using $2N+1\le3N$ proves \eqref{sr:joint-bound}.
\end{proof}

\subsection{A variational curve for every logarithmic dimension ratio}

For $\alpha\in[\alpha_\dagger,1]$ define
\begin{equation}
 \widehat b(\alpha)=
 -\min_{A\ge5/6}\left\{\frac A\alpha+
                  \int_0^1\phi(At^{-1-\alpha})\,dt\right\}.
 \label{sr:optimized-slack}
\end{equation}
The minimum exists and is unique. Convexity follows from $\phi$,
with strictness supplied by its unchanged tail. Uniform coercivity
follows from the lower bound
$A-\log A-3-E(5/6)$, so all minimizing $A$ lie in a fixed compact
interval. Continuity follows by taking convergent subsequences of
minimizers. Equation~\eqref{sr:critical-identity} gives
$\widehat b(\alpha_\dagger)=0$ and
$\widehat b(\alpha)>0$ for $\alpha>\alpha_\dagger$; it is strictly
increasing, since at fixed $\mu$ the integral decreases with $\alpha$
and the admissible set $\mu\ge5/(6\alpha)$ expands.

The floor $\phi(u)\ge-\log u-1-E(A)$ for $u\ge A$ gives
$\widehat b(\alpha)\le1+\alpha+\log\alpha+E(A)$ at its minimizer.
Thus the empty-cutoff condition holds. Since
$4\alpha e^{1+\alpha+E(A)}<40$, Proposition~\ref{sr:source}
gives admissible parameters $(\alpha,\widehat b(\alpha),40)$.

\begin{theorem}[All logarithmic ratios]\label{sr:variational}
For $c>0$ put
\begin{equation}
 \mathcal E(c)=2-
 \max_{\alpha\in[\alpha_\dagger,1]}
 (1-\alpha)\min\left\{1,\frac{c\widehat b(\alpha)}{3+\alpha}\right\}.
 \label{sr:variational-curve}
\end{equation}
If $d_N/\log N\to c>0$, then
$\limsup[-\log V^{\mathbb R}_{N,d_N}]/\log N\le\mathcal E(c)$.
Moreover
\begin{equation}
 \mathcal E(c)=p_\dagger+\frac{a_\dagger}{c}+O(c^{-2})
 \qquad(c\to\infty).
 \label{sr:large-c}
\end{equation}
\end{theorem}
\begin{proof}
The maximum exists by continuity. Fix an interior $\alpha$ and take
$M=\lfloor(\log N)^{1/3}\rfloor$ in Theorem~\ref{sr:insertion}.
Choose $\log k/\log N$ arbitrarily close from below to
$\min\{1,c\widehat b(\alpha)/(3+\alpha)\}$.
Every other term in \eqref{sr:finite-condition} is $o(\log N)$,
which proves the corresponding gain. Maximizing over fixed parameters
gives \eqref{sr:variational-curve}.

Near the critical point the minimizing multiplier is interior and
depends smoothly on $\alpha$; hence
$\widehat b(\alpha_\dagger+\delta)=B_\dagger\delta+O(\delta^2)$.
Both $\widehat b(\alpha)/(3+\alpha)$ and
$(1-\alpha)\widehat b(\alpha)/(3+\alpha)$ increase on a fixed
right neighborhood of $\alpha_\dagger$. In that neighborhood the
unsaturated gain increases and the saturated gain decreases. Their
junction $c\widehat b(\alpha)=3+\alpha$ is the unique maximum.
For large $c$ it is also the global maximum: outside that neighborhood
the gain stays below $1-\alpha_\dagger$ by a fixed amount.
Expansion at the junction proves \eqref{sr:large-c}.
\end{proof}

\subsection{Weighted selection for sublogarithmic dimensions}

Set
\begin{equation}
 \begin{gathered}
 \beta_w=\frac{5271}{5000},\quad \tau_w=\frac{30069}{40000},
 \quad \alpha_w=\frac{19}{25},\quad \mu_w=\frac{287783}{200000},\\
 \phi_w(u)=\begin{cases}\log4-2+\beta_w(2-u),&u\le2,\\
 \gamma(u),&u\ge2.\end{cases}
 \end{gathered}
 \label{sr:weighted-parameters}
\end{equation}

\begin{proposition}[Weighted selection bound]\label{sr:weighted}
The triple $(\alpha_w,\tau_w,20)$ is admissible.
\end{proposition}
\begin{proof}
Put $R_w=9/10$ and $e_0(r)=\beta_w(r-1)-\log r$.
It decreases on $[1/2,R_w]$, is positive at $1/2$ and negative
at $R_w$. Use $e=(e_0)_+$ below $R_w$ and zero above.
The function $\phi_w$ is convex and decreasing, and majorizes
$\gamma(2r)-2e(r)$ for $r\ge1/2$. Between the lower zero of $e_0$
and $1$, this follows from convexity of $e_0$ and its endpoint values.

The left premaximum curvature for $r<R_w$ is at least
$3/(4R_w^2)$, so Lemma~\ref{sr:directed} uses
$v=\sqrt{Ce_0(r)}$, $C=8(1+R_w^2)/3=362/75$.
Use the global growth line $19/20+7A/6$ and set
\[
 H=19/20+(7/6)(1+r-v),\qquad
 F=\tau_w/2+\log(2/(rH))-v-e_0(r).
\]
At $r=1/2$, the shifted argument is greater than $2/5$ and $H>7/6$.
Both inequalities persist on the active interval. The arithmetic
certificate encloses $F$ on all $2048$ equal cells of $[1/2,41/50]$
and proves every enclosure positive. Beyond $41/50$,
$d(r)=\tfrac12(1-\beta_wr)^2-e_0(r)$ is positive and increasing,
so $v''\le0$. Formula~\eqref{sr:direct-curvature} now gives
$F''\ge49/361$, since $H\le19/6$. At $r_0=1751/2000$,
the certificate gives $F(r_0)-F'(r_0)^2/(2(49/361))>1/10000$.
This proves the weighted one-step inequality everywhere.

Induction in \eqref{sr:recursion} contributes $\tau_w q$ after
squaring. Let $E_w(A)=\sup_{u\ge A}(\gamma(u)-\phi_w(u))_+$.
For $A<2$ it is $\max\{\gamma(A)-\phi_w(A),0\}$.
At $A=\mu_w\alpha_w$ we have $1<A<2$, so the directed domain
and omitted-cell condition hold. Formula~\eqref{sr:correction}
with $U=2$, $\beta=2\beta_w$, and one certified moment proves
$J_w(\alpha_w,\mu_w)<-\tau_w$. It also proves
\[
 4\alpha_w\exp(1+\alpha_w+E_w(A)-\tau_w)<20,
 \qquad \tau_w<1+\alpha_w+E_w(A)+\log\alpha_w.
\]
Proposition~\ref{sr:source}, with $b_*=\tau=\tau_w$, proves the
claim. The factor $e^{-\tau_w}$ in the coefficient comes from
$q=(q+1)-1$, and the same competitor supplies the terminal bound.
\end{proof}

\begin{corollary}[Growing sublogarithmic dimension]\label{sr:sublog}
If $d_N\to\infty$ and $d_N=o(\log N)$, then
\begin{equation}
 \log\bigl(N^2V^{\mathbb R}_{N,d_N}\bigr)
 \ge\frac{90207}{1880000}d_N-O(\sqrt{d_N}).
 \label{sr:sublog-bound}
\end{equation}
For $d_N/\log N\to c>0$, the bound in
Theorem~\ref{sr:variational} may additionally be combined with the gain
$(1-\alpha_w)\min\{1,c\tau_w/(3+\alpha_w)\}$ by taking the larger gain.
\end{corollary}
\begin{proof}
Use Proposition~\ref{sr:weighted}, take
$M$ of order $\sqrt{d_N}$, and choose
$\log k=\tau_wd_N/(3+\alpha_w)-C\sqrt{d_N}$ with sufficiently large
fixed $C$. Then $k\to\infty$, $k\le N$, and
\eqref{sr:finite-condition} holds. Its insertion terms are
$O(\sqrt{d_N})$. The gain is exactly
$(1-\alpha_w)\tau_w/(3+\alpha_w)=90207/1880000$.
The fixed-ratio statement follows by the same cutoff argument as
Theorem~\ref{sr:variational}.
\end{proof}
