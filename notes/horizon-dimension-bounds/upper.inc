\section{The constructive upper comparison}
\label{app:upper}
The composition theorems of Grimmer--Shu--Wang~\cite[Theorems 1 and 3]{gsw}
give the following recursion. Each schedule has a type, S or F, and a
positive parameter, equal to the reciprocal rate in their terminology.
The empty schedule has both types and parameter one.
An S-join takes two type S schedules with parameters $x,y$ and gives
a type S schedule. An F-join takes a type S schedule of parameter $x$
followed by a type F schedule of parameter $y$ and gives a type F
schedule. The output parameters are, respectively,
\[
 J_S(x,y)=\frac{x+y+\sqrt{x^2+6xy+y^2}}2,\qquad
 J_F(x,y)=\frac{4x+y+\sqrt{y^2+8xy}}2.
\]
For input schedules $a,b$, each join forms $[a,\mu,b]$, where
\[
 \mu_S=1+\frac{\sqrt{x^2+6xy+y^2}-x-y}{2},\qquad
 \mu_F=1+\frac{\sqrt{y^2+8xy}-y}{4}.
\]
The functions $J_S,J_F$ are increasing and homogeneous of degree one.
Every type F schedule constructed by this recursion has terminal gap
at most $1/(2z)$ in every dimension, where $z$ is its parameter.
A binary tree records a sequence of joins: each leaf is an empty
schedule, and each internal vertex inserts one positive step.
A tree with $m$ leaves therefore gives a schedule with $m-1$ steps.

\subsection{Schedules for three, four, and five steps}
The following positive schedules and upper bounds in every dimension
are given by Grimmer--Shu--Wang~\cite[Sections~3.2.2--3.2.3]{gsw}.
Put $\rho=1+\sqrt2$ and define
\[
 x=(\rho+1+\sqrt{\rho^2+6\rho+1})/2.
\]
\begin{center}
\begin{tabular}{@{}cll@{}}
\toprule
$N$ & Schedule & Upper bound\\
\midrule
3 & $(\sqrt2,\rho,3/2)$ & $(3-2\sqrt2)/4<9/200$\\
4 & $(\sqrt2,(\sqrt{10+8\sqrt2}-\sqrt2)/2,
              \sqrt{1+2x},3/2)$ & $<1/32$\\
5 & $(\sqrt2,2,\sqrt2,\sqrt{7+4\sqrt2},3/2)$ & $<5/206<1/41$\\
\bottomrule
\end{tabular}
\end{center}
The type S schedules
$(\sqrt2)$, $(\sqrt2,x-\rho)$, and $(\sqrt2,2,\sqrt2)$ have
parameters $\rho$, $x=J_S(\rho,1)$, and
$\rho^2=J_S(\rho,\rho)$, respectively; here
$x-\rho=(\sqrt{10+8\sqrt2}-\sqrt2)/2$.
Joining a type S schedule of parameter $u$ to the type F schedule
$(3/2)$, of parameter $4$, inserts the step $\sqrt{1+2u}$.
The three resulting type F schedules therefore have parameters
$J_F(\rho,4)$, $J_F(x,4)$, and $J_F(\rho^2,4)$.
For the four-step bound, $x>4$ implies $J_F(x,4)>16$.
For the five-step bound, $\rho^2>29/5$ and
$\sqrt{1+2\rho^2}>7/2$ imply $J_F(\rho^2,4)>103/5$.
The scalar supplement verifies these radical comparisons by squaring positive
quantities and comparing rational numbers.

\subsection{A finite certificate for all horizons}
The certificate below refines the numerical upper comparison for the
basic composition family of Grimmer--Shu--Wang
\cite[Section~4.2 and Theorem~5]{gsw}. Their displayed coefficient is
$0.42312/2=0.21156$ in our normalization, valid for $N\ge2^{18}-1$.
We certify $0.211556239176$ for $N\ge2097151$.

Put $Q_0=2^{80}$. The supplement records one selected S-tree and one
selected F-tree for each leaf count $1\le m\le4194303$.
A split specifies two smaller children. Starting from numerator $Q_0$
at each empty tree, replace each square root in the join formula by
its integer square root and round the parent numerator down.
Monotonicity proves inductively that the exact tree parameter is at
least the resulting integer $A_m/Q_0$. Equivalently, every parent
comparison has the form
\[
 2c-B\le0\quad\hbox{or}\quad(2c-B)^2\le R,
\]
with $(B,R)=(a+b,a^2+6ab+b^2)$ for S and
$(B,R)=(4a+b,b^2+8ab)$ for F.
The joining steps themselves are defined by the exact child parameters.

The finite seed certificate proves
\begin{equation}
 \frac{Q_0(m+1)^s}{2A_m}\le
 \frac{211556239176}{10^{12}},\qquad
 2097152\le m\le4194303,
 \label{eq:large-seeds}
\end{equation}
where $A_m$ denotes the F numerator.
Here is a fully rational enclosure procedure for the powers in this
comparison. Use precision $2^{128}$, bound logarithms by
\[
 \log x=2\sum_{j=0}^{79}\frac{t^{2j+1}}{2j+1}+R,
 \qquad t=\frac{x-1}{x+1},\qquad
 0\le R\le\frac{2t^{161}}{161(1-t^2)},
\]
and bound the exponential by its first 81 Taylor terms and the
geometric tail beginning at degree 81. Every operation is rounded
outward. This encloses $s=\log(1+\sqrt2)/\log2$ and the powers
at 16385 equally spaced nodes of $[1,2]$.
Since $1<s<2$, the graph of $x^s$ lies below each chord between
upper node values. Outward multiplication by $(1+\sqrt2)^{21}$
therefore bounds the powers throughout $[2^{21},2^{22}]$.
For each integer $m$ in \eqref{eq:large-seeds}, substitute $m+1$
in this chord and clear positive denominators.
The certificate comprises 8388604 selected joins and 2097152 seed
inequalities. The programs and split data are in
\path{supplement/joint-horizon-dimension}.

To extend the seed bound, we use the doubling construction of
Grimmer--Shu--Wang~\cite[Lemma~10]{gsw} in terms of composition trees.
Replace each empty S leaf by $[\sqrt2]$
and each empty F leaf by $[3/2]$. Their parameters are $1+\sqrt2$
and $4$, respectively. The joins are increasing and homogeneous,
so this replacement multiplies the root parameter by at least
$\rho=1+\sqrt2$ while doubling the number of leaves.
For $n=N+1\ge2^{21}$, choose $j\ge0$ such that
$m=\lfloor n/2^j\rfloor\in[2^{21},2^{22}-1]$.
After $j$ replacements, append unit steps to reach horizon $N$.
The descent inequality ensures that padding cannot increase the gap.
Because $n<2^j(m+1)$ and $\rho=2^s$, the resulting gap is at most
\[
 \frac{Q_0}{2A_m\rho^j}
 \le\frac{211556239176}{10^{12}}(N+1)^{-s}.
\]

A smaller certificate supplies the all-$N$ constant in
\eqref{eq:comparison}. It verifies a bound of $3/10$ for
$2\le N\le62$ and
$Q_0(m+1)^s/(2A_m)\le219/1000$ for $64\le m\le127$.
The same leaf replacement covers all $N\ge63$.
These comparisons use $s<159/125$, proved by expanding
$(1+\sqrt2)^{125}$ and comparing it with $2^{159}$ by integer
squares. Both rational constants are smaller than $(1+\sqrt2)/8$.
For $N=1$, the step $3/2$ has gap $1/8$, giving equality in the
claimed all-horizon upper bound.
