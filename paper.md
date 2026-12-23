---
title: "Riesz means and counting functions of the massless MIT bag Dirac operator on the disk and the ball"
description: "A sharp Berezin type inequality for the first Riesz mean, a two-term law, and unbounded oscillation of the counting function on both sides of the Weyl term, for the infinite mass Dirac operator on the disk and the MIT bag Dirac operator on the ball."
author: "Michaël Perreault"
date: "2026-12-23"
format: "article"
mainfont: "Latin Modern Roman"
mainfontoptions: "SmallCapsFont=Latin Modern Roman Caps"
sansfont: "Latin Modern Sans"
monofont: "Latin Modern Mono"
greekfont: "cmunrm.otf"
greekfontoptions: "BoldFont=cmunbx.otf,ItalicFont=cmunti.otf,BoldItalicFont=cmunbi.otf"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Riesz means of the MIT bag Dirac operator"
header-includes:
  - \newtheorem{proposition}{Proposition}
---

Michaël Perreault, ORCID 0009-0003-0017-7658, Independent researcher.

**Abstract.** Let $N(k)$ count the eigenvalues in $(0,k)$ of the massless Dirac operator with infinite mass boundary conditions on the unit disk, or with MIT bag boundary conditions on the unit ball, and let $W_0(k)$ be its Weyl term, $k^2/4$ on the disk and $4k^3/(9\pi)$ on the ball. We prove that $\int_0^kN<\int_0^kW_0$ for every $k>0$, a Berezin type inequality with the semiclassical constant. We also prove the two-term laws $\int_0^k(N-W_0)=-k/12+O(k^{2/3})$ on the disk and $-k^2/(3\pi)+O(k^{5/3})$ on the ball. The corresponding inequality for $N$ itself fails: $N-W_0$ exceeds a fixed positive multiple of $k^{1/2}$ on the disk, and of $k^{3/2}$ on the ball, at arbitrarily large $k$, and is below a negative multiple at arbitrarily large $k$. The smallest order from which the Riesz mean inequality holds lies in $[0.653,1)$ for the disk and in $[0.5,1)$ for the ball. The proofs use an estimate for one angular mode with explicit constants, and a computation in outward-rounded interval arithmetic for $k\le1620$ on the disk and $k\le3850$ on the ball.

**Keywords.** Dirac operator, MIT bag model, infinite mass boundary condition, Riesz means, Weyl law, Pólya inequality, Bessel functions, interval arithmetic.

*Version 1.0.1, 2026-12-23. DOI: [10.5281/zenodo.25571375](https://doi.org/10.5281/zenodo.25571375). CC BY 4.0; the accompanying code is MIT-licensed.*

# Introduction {#sec.intro}

The MIT bag model confines a relativistic particle to a cavity by a local boundary condition on the Dirac equation [CJJTW74]. Its planar analogue is the infinite mass condition of Berry and Mondragon [BM87], which also describes graphene quantum dots [BFSV17]. The bag condition is the limit of a Dirac operator on the whole space whose mass outside the cavity tends to infinity [ALMR19]; for the operator itself and its non-relativistic limit see [ALR17]. Most of the spectral work on these operators concerns the first eigenvalue: lower bounds for the gap in [BFSV17], an upper bound attained only by the disk in [LO19].

This paper is about all the eigenvalues at once, on the two domains where they are explicit. Pólya's conjecture, that the Dirichlet counting function never exceeds its Weyl term, holds for the disk and for balls [FLPS23]. For Riesz means of order at least one the inequality holds on every domain, by Berezin [Ber72], with an equivalent form due to Li and Yau [LY83]. The proof of Berezin's inequality uses the fact that Dirichlet eigenfunctions, extended by zero, are admissible for the operator on the whole space. An eigenspinor of a bag operator, extended by zero, is not in the domain of the free Dirac operator, and the spectrum is unbounded in both directions, so the argument is not available as it stands. We ask what remains true.

**Setting.** On the unit disk (dimension 2, two components) and the unit ball (dimension 3, four components) let $0<\lambda_1\le\lambda_2\le\cdots$ be the positive eigenvalues of the massless operator, repeated according to multiplicity. The negative ones are their opposites. Separation of variables, recalled in Section \ref{sec.modes}, shows that they are the positive roots $r$ of
$$
J_{\kappa-1/2}(r)^2=J_{\kappa+1/2}(r)^2 ,\qquad
\begin{cases}\kappa\in\{\tfrac12,\tfrac32,\tfrac52,\dots\},\ \mu_\kappa=1&\text{(disk)},\\ \kappa\in\{1,2,3,\dots\},\ \mu_\kappa=2\kappa&\text{(ball)},\end{cases}
\tag{1}
$$
each counted $\mu_\kappa$ times. Put $N(k)=\#\{j:\lambda_j<k\}$, and for $\gamma>0$ put $R_\gamma(k)=\sum_j(k-\lambda_j)_+^\gamma$. The Weyl terms are
$$
W_0(k)=\frac{k^2}{4}\ \text{(disk)},\qquad W_0(k)=\frac{4k^3}{9\pi}\ \text{(ball)},\qquad W_\gamma(k)=\gamma\int_0^k(k-t)^{\gamma-1}W_0(t)\,dt ,
$$
so that $W_1=k^3/12$ on the disk and $W_1=k^4/(9\pi)$ on the ball, and $R_1(k)=\int_0^kN$.

```{=latex}
\begin{theorem}[First Riesz mean]\label{thm.main}
On the disk and on the ball, $R_1(k)<W_1(k)$ for every $k>0$.
\end{theorem}
```

<!-- statement
id: thm.main
label: PROVED
certificate: code/out/cert_mitbag_O2.txt, code/out/cert_tail.txt
-->

By the Legendre transform the theorem is equivalent to a lower bound for sums of eigenvalues, in the form of Li and Yau.

```{=latex}
\begin{corollary}\label{cor.sums}
For every $n\ge1$,
\[
\sum_{j=1}^n\lambda_j>\tfrac43\,n^{3/2}\ \text{(disk)},\qquad
\sum_{j=1}^n\lambda_j>\tfrac34\Bigl(\frac{9\pi}{4}\Bigr)^{1/3}n^{4/3}\ \text{(ball)}.
\]
\end{corollary}
```

<!-- statement
id: cor.sums
label: PROVED
-->

```{=latex}
\begin{theorem}[Two-term law]\label{thm.two}
As $k\to\infty$,
\[
R_1(k)=\frac{k^3}{12}-\frac{k}{12}+O(k^{2/3})\ \text{(disk)},\qquad
R_1(k)=\frac{k^4}{9\pi}-\frac{k^2}{3\pi}+O(k^{5/3})\ \text{(ball)}.
\]
\end{theorem}
```

<!-- statement
id: thm.two
label: PROVED
-->

```{=latex}
\begin{theorem}[Oscillation of the count]\label{thm.osc}
Let $e=1/2$ on the disk and $e=3/2$ on the ball. Then
\[
\limsup_{k\to\infty}\frac{N(k)-W_0(k)}{k^{e}}>0,\qquad
\liminf_{k\to\infty}\frac{N(k)-W_0(k)}{k^{e}}<0 .
\]
\end{theorem}
```

<!-- statement
id: thm.osc
label: PROVED
-->

In particular neither $N\le W_0$ nor $N\ge W_0$ holds for all large $k$, on either domain. No term of order $k$ (disk) or $k^2$ (ball), the order of a boundary term, appears in the average of $N-W_0$. The oscillation in Theorem \ref{thm.osc} is that of the family of square orbits: in the proof it is isolated at the frequency $4\sqrt2$, the length of the inscribed square. The gap of Theorem \ref{thm.two}, divided by its order, is drawn in Figure \ref{fig.gap}.

\begin{figure}[H]
\centering
\includegraphics[width=\linewidth]{figures/riesz_gap.pdf}
\caption{The scaled gap $(W_1-R_1)/k$ on the disk (left) and $(W_1-R_1)/k^2$ on the ball (right) for $5\le k\le120$, with the limits $1/12$ and $1/(3\pi)$ of Theorem \ref{thm.two} dashed. The roots are computed in floating point; the picture illustrates the law and is no part of a proof.\label{fig.gap}}
\end{figure}

Averaging repairs the inequality. If $R_\gamma\le W_\gamma$ for all $k$ then $R_{\gamma'}\le W_{\gamma'}$ for all $\gamma'>\gamma$, because $R_{\gamma'}$ is an average of $R_\gamma$ with a positive weight [AL78]. Let $\gamma_*$ be the infimum of the orders $\gamma$ for which $R_\gamma\le W_\gamma$ on $(0,\infty)$.

```{=latex}
\begin{theorem}[Critical order]\label{thm.gamma}
$0.653\le\gamma_*<1$ on the disk and $0.5\le\gamma_*<1$ on the ball.
\end{theorem}
```

<!-- statement
id: thm.gamma
label: PROVED
certificate: code/out/cert_riesz_ratio.txt
-->

**Method.** Each mode is described by a Prüfer angle. Section \ref{sec.lemd} compares the first Riesz mean of the mode with an explicit smooth function and an explicit periodic one, with an error of size $\kappa k^2/(k^2-\kappa^2)^2$ and numerical constants. Summation over the modes is treated in Section \ref{sec.sum}, large $k$ in Section \ref{sec.tail}, and bounded $k$ in Section \ref{sec.cert} by a computation with certified rounding. Theorem \ref{thm.osc} is proved in Section \ref{sec.osc} and Theorem \ref{thm.gamma} in Section \ref{sec.gamma}.

**Related work.** Zhang [Zha26] proves a one-term Weyl law, credited there to Berry and Mondragon, and a Pleijel type bound for infinite mass operators on planar domains. The self-adjointness and infinite mass limit on Lipschitz domains are studied in [BKMP26], and the lowest eigenvalue on rectangles in [KLS26]. A search of arXiv, OpenAlex, Crossref, Zenodo, GitHub, Hexagon and a general web search engine, on 2026-12-22 and 2026-12-23, found no earlier proof of a result on Riesz means, a Pólya type inequality or a two-term law for these operators.

The size of the second term was known heuristically. Madsen [Mad94] uses a smooth density of states for massless quarks in a bag, crediting earlier work, in which the surface term vanishes and the curvature coefficient is $-1/(24\pi^2)$. For the unit ball and two spin states this gives $-k^2/(3\pi)$ in $R_1$, which is the second term of Theorem \ref{thm.two} on the ball. For graphene billiards with infinite mass edges, Wurm, Richter and Adagideli [WRA11] find that the boundary length term of the averaged density of states vanishes. What is new here is the proof, the error term and the inequality.

# One mode {#sec.modes}

On the disk the components of an eigenspinor of angular momentum $m+\frac12$ are multiples of $J_m(kr)e^{im\varphi}$ and $J_{m+1}(kr)e^{i(m+1)\varphi}$, and the infinite mass condition reads $J_m(k)=J_{m+1}(k)$, $m\in\mathbb Z$ [BM87]. For $m<0$ the relation $J_{-n}=(-1)^nJ_n$ turns this into $J_{n}(k)=-J_{n+1}(k)$ with $n=-m-1\ge0$. The two families together give (1) with $\kappa=n+\frac12$. On the ball the radial functions are the spherical Bessel functions of orders $\kappa-1$ and $\kappa$, the two signs of the spin-orbit number give the two signs in $J_{\kappa-1/2}=\pm J_{\kappa+1/2}$, and each has multiplicity $2j+1=2\kappa$ [CJJTW74].

Fix $\kappa>0$ and write
$$
s=\frac\kappa x,\quad D=\sqrt{x^2-\kappa^2},\quad G=D-\kappa\arccos\frac\kappa x,\quad w=\frac xD,\quad g=\frac{\kappa x}{D^3},\quad q=wg=\frac{\kappa x^2}{D^4}.
$$
Then $G'=D/x$, $w'=-\kappa^2/D^3$, $g'=-\kappa(2x^2+\kappa^2)/D^5$, and $w,g,q$ decrease on $(\kappa,\infty)$. When these functions are written without argument outside an integral they are taken at $x=k$.

Let $u=\sqrt xJ_{\kappa-1/2}$ and $v=\sqrt xJ_{\kappa+1/2}$. The recurrences of Bessel functions give $u'=su-v$, $v'=u-sv$. Hence $\theta=\arg(u+iv)$, continuous with $\theta(0^+)=0$, satisfies
$$
\theta'=1-s\sin2\theta .
\tag{2}
$$
The roots of the mode are the points where $\theta\in\frac\pi4+\frac\pi2\mathbb Z$.

```{=latex}
\begin{lemma}\label{lem.A}
There is no root in $(0,\kappa]$, and on $(\kappa,\infty)$ the angle $\theta$ increases and takes each value $\frac\pi4+\frac{n\pi}2$, $n\ge0$, exactly once.
\end{lemma}
```

<!-- statement
id: lem.A
label: PROVED
-->

*Proof of Lemma \ref{lem.A}.* Let $\delta=\frac\pi4-\theta$. Then $\delta'=s\cos2\delta-1=(s-1)-2s\sin^2\delta\ge-2s\delta^2$ on $(0,\kappa]$, and $\delta>0$ near $0$. The solution of $\delta'=-2s\delta^2$ with a positive initial value stays positive, so $\delta>0$ on $(0,\kappa]$. For $x>\kappa$ we have $\theta'\ge1-s>0$, and $\theta'\to1$. $\square$

For $x>\kappa$ put $\psi=\theta-\frac\pi4$ and define $\varphi$ by
$$
\tan\varphi=\sqrt{\frac{1+s}{1-s}}\,\tan\psi ,
$$
with $\varphi$ and $\psi$ in the same interval between consecutive multiples of $\frac\pi2$. From $\psi'=1-s\cos2\psi$, from $\cos^2\psi+\frac{1+s}{1-s}\sin^2\psi=\frac{1-s\cos2\psi}{1-s}$ and from $\bigl(\log\sqrt{(1+s)/(1-s)}\bigr)'=-\kappa/D^2$ we get
$$
\varphi'=\frac Dx-\frac{\kappa}{2D^2}\sin2\varphi ,\qquad\text{that is}\qquad 1=w\varphi'+\frac g2\sin2\varphi .
\tag{3}
$$
The second form is used many times below: it lets us insert $\varphi'$ into an integral at the price of a smaller term. The roots are the points $\varphi=n\pi/2$, $n\ge0$. With $\Phi=2\varphi/\pi$ the number of roots of the mode below $k$ is $N_\kappa(k)=\lfloor\Phi(k)\rfloor+1$ for $k>\kappa$, apart from the roots themselves. As $x\to\kappa^+$, $\psi$ tends to a negative limit and $\varphi\to-\frac\pi2$.

```{=latex}
\begin{lemma}\label{lem.eps}
Let $\varepsilon=\varphi-G+\frac\pi4$. Then for $k>\kappa$
\[
\varepsilon(k)=\int_k^\infty\frac{\kappa}{2D^2}\sin2\varphi\,dx,\qquad
|\varepsilon(k)|\le g\Bigl(\frac12+\frac s{12}\Bigr).
\]
\end{lemma}
```

<!-- statement
id: lem.eps
label: PROVED
-->

*Proof of Lemma \ref{lem.eps}.* By (3), $\varepsilon'=-\frac{\kappa}{2D^2}\sin2\varphi$, which is integrable at infinity, so $\varepsilon(\infty)$ exists. The asymptotics of Bessel functions give $u+iv=\sqrt{2/\pi}\,e^{i(x-\kappa\pi/2)}(1+o(1))$, hence $\theta=x-\kappa\frac\pi2+o(1)$ modulo $2\pi$. Since $G=x-\kappa\frac\pi2+o(1)$ and $\varphi-\psi\to0$, $\varepsilon(\infty)\in2\pi\mathbb Z$. This integer multiple is continuous in $\kappa\ge0$: for fixed $\delta<X$ the angle $\theta(\delta)$ lies in $(0,\frac\pi2)$ and depends continuously on $\kappa$ near a given value once $\delta$ is small, the lift to $[\delta,X]$ is continuous in $\kappa$, and the tail over $[X,\infty)$ is $O(\kappa/X)$ locally uniformly. At $\kappa=0$ we have $u=\sqrt{2/\pi}\cos x$, $v=\sqrt{2/\pi}\sin x$, so $\theta=G=x$ and $\varepsilon=0$. Thus $\varepsilon(\infty)=0$ for all $\kappa$, which is the first formula.

Multiply the integrand by (3). As $\kappa w/(2D^2)=g/2$,
$$
\varepsilon(k)=\int_k^\infty\frac g2\,(\sin^2\varphi)'\,dx+\int_k^\infty\frac{\kappa g}{4D^2}\sin^22\varphi\,dx .
$$
Since $g$ decreases to zero, the second mean value theorem bounds the first integral by $\frac12g(k)$. The second is at most $\int_k^\infty\frac{\kappa^2x}{4D^5}dx=\frac{\kappa^2}{12D^3}=\frac{gs}{12}$. $\square$

# The Riesz mean of one mode {#sec.lemd}

Let
$$
f_\kappa(k)=\frac2\pi\int_\kappa^kG\,dx,\qquad
\mathcal J_\kappa(k)=\sum_{r}(k-r)_+-f_\kappa(k)\quad(k>\kappa),
$$
the sum being over the roots of the mode, and let $S$ and $S_2$ be the functions of period one given on $[0,1)$ by
$$
S(v)=\frac{v-v^2}2-\frac1{12},\qquad S_2'=S,\quad\int_0^1S_2=0 .
$$
$S$ has mean zero, $-\frac1{12}\le S\le\frac1{24}$, $S'=\frac12-\{v\}$ off the integers, and $\max|S_2|=\sqrt3/216<0.00802$.

```{=latex}
\begin{lemma}[One-mode estimate]\label{lem.D}
For every $\kappa>0$ the limit $\mathcal J_\kappa^\infty$ of the mean values $\frac1X\int_\kappa^X\mathcal J_\kappa$ exists, and for all $k>\kappa$
\[
\Bigl|\mathcal J_\kappa(k)-\Bigl[\mathcal J^\infty_\kappa-\frac{w-1}{12\pi}+\frac\pi2\,w\,S(\Phi)\Bigr]\Bigr|\le q\,(0.2790+0.0802\,s+0.0115\,s^2).
\]
If $\Phi=2\varphi(k)/\pi$ is replaced by $\Phi_0=\frac2\pi G(k)-\frac12$, the same holds with the right side $q\,(0.5290+0.1219\,s+0.0115\,s^2)\le0.6625\,q$.
\end{lemma}
```

<!-- statement
id: lem.D
label: PROVED
-->

*Proof of Lemma \ref{lem.D}.* **An exact identity.** For $x>\kappa$ off the roots,
$$
\mathcal J_\kappa'=\lfloor\Phi\rfloor+1-\frac2\pi G=\frac12-\{\Phi\}+\frac2\pi\varepsilon=S'(\Phi)+\frac2\pi\varepsilon .
$$
By (3), $\bigl(\frac\pi2wS(\Phi)\bigr)'=\frac\pi2w'S(\Phi)+S'(\Phi)-\frac g2\sin2\varphi\,S'(\Phi)$. Subtract and integrate over $[k,\infty)$. The estimates below show that each integral converges, so $\mathcal J_\kappa-\frac\pi2wS(\Phi)$ has a limit, which is $\mathcal J_\kappa^\infty$ because $w\to1$, $\varphi'\to1$ and $S$ has mean zero. Then
$$
\mathcal J_\kappa(k)-\tfrac\pi2wS(\Phi)-\mathcal J_\kappa^\infty=T_1+T_2+T_3,
\tag{4}
$$
$$
T_1=\int_k^\infty\frac\pi2w'S(\Phi)\,dx,\quad T_2=-\int_k^\infty\frac g2\sin2\varphi\,S'(\Phi)\,dx,\quad T_3=-\frac2\pi\int_k^\infty\varepsilon\,dx .
$$
We use the following integrals from $k$ to infinity, in which the right sides are taken at $k$:
$$
\int\frac{\kappa^3x}{D^6}=\frac{s^2q}{4},\qquad \int g^2\le\frac{sq}3 .
\tag{5}
$$
The first is direct. For the second, $-(x/D^4)'=(3x^2+\kappa^2)/D^6\ge3x^2/D^6$ and $g^2=\kappa^2x^2/D^6$.

**The term $T_1$.** Insert (3). Since $\varphi'S(\Phi)=\frac\pi2(S_2(\Phi))'$, the first part is $\frac{\pi^2}4\int ww'(S_2(\Phi))'$. The function $|ww'|=\kappa^2x/D^4$ decreases to zero and equals $sq$ at $k$, so this part is at most $\frac{\pi^2}4\cdot2\max|S_2|\,sq\le0.0396\,sq$. The other part is at most $\int\frac\pi2\frac{\kappa^2}{D^3}\frac g2|S(\Phi)\sin\pi\Phi|$. As $|S(v)\sin\pi v|\le\frac1{24}$, this is at most $\frac\pi{96}\cdot\frac{s^2q}4\le0.0082\,s^2q$.

**The term $T_2$.** Let $Q(v)=\int_0^v\sin(\pi t)(\frac12-\{t\})dt$. It vanishes at the integers, is positive on $(0,1)$ and negative on $(1,2)$, has period two, and $\max|Q|=Q(\frac12)=\frac1{2\pi}-\frac1{\pi^2}\le0.05784$. Insert (3). The first part of $T_2$ is $-\frac\pi4\int q\,(Q(\Phi))'$, at most $\frac\pi4\cdot2\max|Q|\,q\le0.0909\,q$ because $q$ decreases to zero. The second is at most $\int\frac{g^2}4\max_v\bigl(\sin^2(\pi v)|\tfrac12-v|\bigr)\le\frac{0.1313}4\cdot\frac{sq}3\le0.0110\,sq$.

**The term $T_3$.** By Lemma \ref{lem.eps} and Fubini's theorem $T_3=-\frac2\pi\int_k^\infty(x-k)\frac\kappa{2D^2}\sin2\varphi\,dx$. Insert (3):
$$
T_3=-\frac2\pi\int_k^\infty\frac h2\,\varphi'\sin2\varphi\,dx-\frac2\pi\int_k^\infty(x-k)\frac{\kappa g}{4D^2}\sin^22\varphi\,dx,\qquad h=(x-k)g .
$$

*(i) The first integral.* It equals $\int\frac{h'}4\cos2\varphi$, since $h$ vanishes at both ends. Insert (3) once more. The main part is $\frac18\int h'w(\sin2\varphi)'$, at most $\frac18\bigl(|h'w|(k)+\mathrm{TV}(h'w)\bigr)$. Here
$$
h'w=\frac{\kappa x\,(-x^3+2kx^2-2\kappa^2x+k\kappa^2)}{D^6},\qquad (h'w)(k)=q,\qquad (h'w)(\infty)=0,
$$
and $(h'w)'$ is $\kappa D^{-8}$ times
$$
2x^5-6kx^4+12\kappa^2x^3-11k\kappa^2x^2+4\kappa^4x-k\kappa^4 .
$$
Take $k=1$, $\sigma=\kappa^2\in(0,1)$ and $x=1+y$. The coefficients of $y^5,\dots,y^0$ are $2$, $4$, $12\sigma-4$, $25\sigma-16$, $4\sigma^2+14\sigma-14$ and $(3\sigma+4)(\sigma-1)$. The third, fourth and fifth change sign at $\sigma=\frac13$, $\sigma=0.64$ and $\sigma=0.811\ldots$ in this order, and the last is negative, so for each $\sigma$ the sequence has exactly one change of sign. By Descartes' rule $h'w$ has one critical point beyond $k$. It falls from $q$ to a negative minimum and rises to zero, so $\mathrm{TV}(h'w)=q+2|\min h'w|$.

For the minimum put $p=1-\sigma$ and $y=x^2-1$, so that $D^2=p+y$ and
$$
-\frac{h'w}{q}=\frac{p^2x\,\bigl[(x-1)(x^2-x+1)-p(2x-1)\bigr]}{(p+y)^3}\le\frac{p^2}{(p+y)^3}\,x(x-1)(x^2-x+1).
$$
The maximum of $p^2(p+y)^{-3}$ over $p>0$ is $\frac4{27y}$, so the right side is at most $\frac4{27}\frac{x(x^2-x+1)}{x+1}$, which increases with $x$ and is at most $0.156$ for $x\le\frac32$. If $x\ge\frac32$ then $2y\ge1\ge p$, so $p^2(p+y)^{-3}$ is at most its value $x^{-6}$ at $p=1$, and the right side is at most $\frac{x-1}{x^3}\cdot\frac{x^2-x+1}{x^2}\le\frac4{27}$. Hence $|\min h'w|\le0.156\,q$, and the main part contributes at most $\frac2\pi\cdot\frac{1+1.312}8\,q\le0.1841\,q$.

The remaining part is at most $\frac2\pi\int\frac{|h'|g}{16}$. Since $h'=g+(x-k)g'$ and $-\int(x-k)gg'=\frac12\int g^2$, it is at most $\frac2\pi\cdot\frac1{16}\cdot\frac32\cdot\frac{sq}3\le0.0200\,sq$.

*(ii) The second integral.* Write $\sin^22\varphi=\frac12(1-\cos4\varphi)$. The constant half gives exactly
$$
-\frac1{4\pi}\int_k^\infty\frac{(x-k)\kappa^2x}{D^5}dx=-\frac{\kappa^2}{12\pi}\int_k^\infty\frac{dx}{D^3}=-\frac{w-1}{12\pi},
$$
the second term of the statement. The other half is $\frac1{4\pi}\int\frac{(x-k)\kappa^2x}{D^5}\cos4\varphi\,dx$. Insert (3). The first part is $\frac1{16\pi}\int m(\sin4\varphi)'$ with $m=(x-k)\kappa^2x^2/D^6$. For $k=1$ and $x=1+y$ the sign of $m'$ is that of a cubic with coefficients $-3$, $-5$, $-1-3\sigma$ and $1-\sigma$, which has one change of sign, so $m$ rises from $0$ to a maximum and falls to $0$. As above, $m/(sq)\le\frac4{27}\frac{x^2}{x+1}\le0.1334$ for $x\le\frac32$ and $m/(sq)\le(x-1)x^{-4}<0.1$ for $x\ge\frac32$. The contribution is at most $\frac{2\cdot0.1334}{16\pi}sq\le0.0054\,sq$. The second part is at most $\frac1{8\pi}\int\frac{(x-k)\kappa^3x^2}{D^8}$, and $(x-k)x^2\le x(x^2-k^2)$ gives
$$
\frac{\kappa^3}{8\pi}\int_k^\infty\frac{x(x^2-k^2)}{(x^2-\kappa^2)^4}dx=\frac{\kappa^3}{96\pi D^4}\le0.0034\,s^2q .
$$

**Sum.** The coefficients add up to at most $0.2750$ for $q$, $0.0760$ for $sq$ and $0.0116$ for $s^2q$. More precisely the last is $\frac\pi{384}+\frac1{96\pi}<0.0115$. This is slightly better than the first claim. For the second, $S$ has Lipschitz constant $\frac12$ and $\Phi-\Phi_0=\frac2\pi\varepsilon$, so the replacement costs at most $\frac12w|\varepsilon|\le q(\frac14+\frac s{24})$ by Lemma \ref{lem.eps}. $\square$

The estimate has no restriction on $k-\kappa$. It is useful only when $q$ is bounded, that is for $k-\kappa$ at least of order $\kappa^{1/3}$; closer to $\kappa$ we use the next lemma.

```{=latex}
\begin{lemma}\label{lem.B}
If $\kappa<k$ and $(k-\kappa)^3\le3.914\,\kappa$, then $N_\kappa(k)\le1$ and
\[
\mathcal J_\kappa(k)\le(k-\kappa)-f_\kappa(k),\qquad f_\kappa(k)\ge\frac{8}{15\pi}\,\frac{(k-\kappa)^2D}{k}\,\frac{2\kappa}{k+\kappa}.
\]
\end{lemma}
```

<!-- statement
id: lem.B
label: PROVED
-->

*Proof of Lemma \ref{lem.B}.* Let $T=\tan\psi$ and $t=x-\kappa$. Then $T'=(1-s)+(1+s)T^2\le\frac t\kappa+2T^2$, and $T(\kappa)<0$. Compare with $Z=-y'/(2y)$, where $y''+\frac{2t}\kappa y=0$, $y(0)=1$, $y'(0)=0$; it satisfies $Z'=\frac t\kappa+2Z^2$, $Z(0)=0$. In the variable $\tau=(2/\kappa)^{1/3}t$ the equation is $y''+\tau y=0$ and the range is $\tau^3\le7.828$. The series
$$
y=1-\frac{\tau^3}{6}+\frac{\tau^6}{180}-\frac{\tau^9}{12960}+\frac{\tau^{12}}{1710720}-\cdots
$$
gives $y>0.0008$ at $\tau^3=7.828$. If $y$ had a zero before this point it would have two, at a distance less than $1.986$. This is impossible by Sturm's theorem, as $\tau<1.986$ makes consecutive zeros at least $\pi/\sqrt{1.986}>2.2$ apart. So $Z$ is finite, $T\le Z<\infty$, and $\psi<\frac\pi2$ on the range: at most one root, which is larger than $\kappa$. For the bound on $f_\kappa$ integrate $G'=D/x\ge\sqrt{2\kappa(x-\kappa)}/k$ twice. This gives $f_\kappa\ge\frac8{15\pi}\sqrt{2\kappa}\,(k-\kappa)^{5/2}/k$, which is at least the stated quantity. $\square$

```{=latex}
\begin{lemma}[The constant]\label{lem.C}
For $\kappa\ge\frac12$, $\mathcal J_\kappa^\infty\le-\dfrac1{12\pi}+\dfrac{0.0158}\kappa$. For $\kappa\ge1$, $\mathcal J^\infty_\kappa\ge-\dfrac{(1+3/\kappa)^2}{12\pi}$.
\end{lemma}
```

<!-- statement
id: lem.C
label: PROVED
-->

*Proof of Lemma \ref{lem.C}.* **A formula for the constant.** Let $\nu=\kappa-\frac12$, $r=\sqrt{z^2+\kappa^2}$ and
$$
H(z)=\log\bigl[\pi z\,(I_\nu(z)^2+I_{\nu+1}(z)^2)\bigr]-2\Bigl(r+\kappa\log\frac z{\kappa+r}\Bigr),\qquad z>0 .
$$
The function $x^{-2\nu}(J_\nu^2-J_{\nu+1}^2)$ is even and entire of order one, and its zeros are $\pm$ the roots of the mode, which are real as eigenvalues of a self-adjoint operator. At $x=iz$ it is $z^{-2\nu}(I_\nu^2+I_{\nu+1}^2)$. Hadamard's product gives
$$
\log\frac{z^{-2\nu}(I_\nu^2+I_{\nu+1}^2)}{\text{const}}=\sum_r\log\Bigl(1+\frac{z^2}{r^2}\Bigr)=\int_0^\infty N_\kappa(t)\frac{2z^2}{t(t^2+z^2)}dt .
$$
With $f'_\kappa=\frac2\pi G$ in place of $N_\kappa$, the $z$ derivative of the last integral is
$$
\frac{4z}\pi\int_\kappa^\infty\frac{\sqrt{t^2-\kappa^2}}{t(t^2+z^2)}dt=\frac{2(r-\kappa)}z=\frac d{dz}\Bigl[2r+2\kappa\log\frac z{\kappa+r}-2\kappa\log z\Bigr].
$$
Hence $H'(z)=\int\mathcal J_\kappa'(t)\frac{4zt}{(t^2+z^2)^2}dt$. Since $H(z)\to0$ as $z\to\infty$ and $\mathcal J_\kappa$ is bounded,
$$
H(z)=-\int_\kappa^\infty\mathcal J'_\kappa(t)\frac{2t}{t^2+z^2}dt=\int_\kappa^\infty\mathcal J_\kappa(t)\frac{2(z^2-t^2)}{(t^2+z^2)^2}dt .
$$
Integration over $0<z<Z$ gives $-\frac1\pi\int_0^ZH\,dz=\frac2\pi\int_\kappa^\infty\mathcal J_\kappa(t)\frac Z{Z^2+t^2}dt$, a Poisson mean of $\mathcal J_\kappa$. By Lemma \ref{lem.D} it tends to $\mathcal J_\kappa^\infty$, so
$$
\mathcal J_\kappa^\infty=-\frac1\pi\int_0^\infty H(z)\,dz .
$$

**A differential equation.** Let $\tan\chi=I_{\nu+1}/I_\nu$, $\tan\eta=z/\kappa$ and $U=\eta-2\chi$. The recurrences of $I_\nu$ give $\chi'=\cos2\chi-\frac\kappa z\sin2\chi=\frac rz\sin U$ and
$$
U'=\frac\kappa{r^2}-\frac{2r}z\sin U,\qquad H'=-\frac{2r}z(1-\cos U).
\tag{6}
$$
Integrating by parts, $\mathcal J_\kappa^\infty=-\frac2\pi\int_0^\infty r(1-\cos U)\,dz$. Near zero $U=\frac z{\kappa(2\kappa+1)}+O(z^2)$. Two functions $U_1,U_2$ that vanish at $0$ like $O(z)$, the second satisfying (6) for $U'$ with $\le$ and the first with $=$, are ordered $U_1\ge U_2$, as follows from multiplication of the equation for $U_1-U_2$ by an integrating factor of order $z^{2\kappa}$. The same holds with the inequalities reversed.

**Upper bound.** Let $V=\kappa z/(2r^3+r^2)$. Then $V'\le\frac{\kappa}{r^2(2r+1)}=\frac\kappa{r^2}-\frac{2r}zV\le\frac\kappa{r^2}-\frac{2r}z\sin V$. So $U\ge V$, and $0<V\le0.1925/\kappa<1$, $U<\frac\pi2$. Hence $1-\cos U\ge\frac{V^2}2-\frac{V^4}{24}$. We have $(2r+1)^{-2}\ge\frac1{4r^2}(1-\frac1r)$, $\int_0^\infty z^2r^{-5}dz=\frac1{3\kappa^2}$ and $\int_0^\infty z^2r^{-6}dz=\frac\pi{16\kappa^3}$, so
$$
\frac1\pi\int_0^\infty rV^2dz\ge\frac1{12\pi}-\frac1{64\kappa}.
$$
As $V^2\le\frac{0.0371}{\kappa^2}$ and $V\le\frac{\kappa z}{2r^3}$, the quartic term is at most $\frac1{12\pi}\cdot\frac{0.0371}{\kappa^2}\cdot\frac1{12}\le\frac{0.00017}\kappa$. The sum of the two corrections is less than $0.0158/\kappa$.

**Lower bound.** Let $V=A\kappa z/r^3$ with $A=\frac12(1+\frac3\kappa)$. Then
$$
\frac{r^2}\kappa\Bigl(V'+\frac{2r}z\sin V\Bigr)\ge A\,\frac{\kappa^2-2z^2}{r^3}+2A\Bigl(1-\frac{V^2}6\Bigr)\ge2A\Bigl(1-\frac{0.3143}\kappa-\frac{0.0247A^2}{\kappa^2}\Bigr).
$$
For $\kappa\ge2$ we have $A\le\frac54$ and the right side is at least $(1+\frac3\kappa)(1-\frac{0.334}\kappa)\ge1$; for $\kappa=1$ and $\kappa=\frac32$ it is at least $2.2$. So for the values of $\kappa$ in (1) with $\kappa\ge1$ we get $U\le V$ and $1-\cos U\le\frac{V^2}2$, whence $\mathcal J_\kappa^\infty\ge-\frac{A^2}{3\pi}$. $\square$

For $\kappa=\frac12$ the constant is finite by Lemma \ref{lem.D}. Hence $\mathcal J_\kappa^\infty=-\frac1{12\pi}+O(1/\kappa)$ over the values of $\kappa$ in (1). Together the lemmas give, for all $k>\kappa$,
$$
\mathcal J_\kappa(k)\le-\frac w{12\pi}+\frac{0.0158}\kappa+\frac\pi2wS(\Phi_0)+0.6625\,q .
\tag{7}
$$

# Summation over the modes {#sec.sum}

Since $\sum_r(k-r)_+=f_\kappa(k)+\mathcal J_\kappa(k)$ in each mode with $\kappa<k$, and modes with $\kappa\ge k$ have no root below $k$,
$$
R_1(k)-W_1(k)=\Bigl[\sum_{\kappa<k}\mu_\kappa f_\kappa(k)-W_1(k)\Bigr]+\sum_{\kappa<k}\mu_\kappa\mathcal J_\kappa(k).
\tag{8}
$$
```{=latex}
\begin{lemma}[Smooth sums]\label{lem.smooth}
For $k\ge1.1$,
\[
\Bigl|\sum_{\kappa<k}f_\kappa(k)-\frac{k^3}{12}+\frac k{24}\Bigr|\le0.0052\Bigl(1+\mathrm{arccosh}\frac k{0.1925}\Bigr)\ \text{(disk)},
\]
\[
\Bigl|\sum_{\kappa<k}2\kappa f_\kappa(k)-\frac{k^4}{9\pi}+\frac{k^2}{6\pi}\Bigr|\le0.0400\,k\ \text{(ball)}.
\]
\end{lemma}
```

<!-- statement
id: lem.smooth
label: PROVED
-->

*Proof of Lemma \ref{lem.smooth}.* As a function of $\kappa$ on $[0,k]$, $F(\kappa)=f_\kappa(k)=\frac2\pi\bigl(\frac{kD}2+\frac{\kappa^2}2\mathrm{arccosh}\frac k\kappa-\kappa k\arccos\frac\kappa k\bigr)$, and
$$
F'=\frac2\pi\Bigl(\kappa\mathrm{arccosh}\frac k\kappa-k\arccos\frac\kappa k\Bigr),\qquad F''=\frac2\pi\mathrm{arccosh}\frac k\kappa ,\qquad F(k)=F'(k)=F''(k)=0 .
$$

*Disk.* The integral $\int_0^kF$ is $k^3/12$ and $F'(0)=-k$. The Euler-Maclaurin formula for the midpoint rule, with $F$ extended by zero beyond $k$, gives the terms $\frac{k^3}{12}-\frac k{24}$ and an error at most $\int_0^k|F'''||b_3|$. Here $|b_3|=|S_2(\cdot+\frac12)|$ is at most $\min(\frac\kappa{24},0.00802)$ for $\kappa\le\frac12$ and at most $0.00802$ everywhere, and $|F'''|=\frac{2k}{\pi\kappa D}$. The integration by parts at $0$ is justified because $b_3(\kappa)=O(\kappa)$ and $F''$ is logarithmic. Split at $a=0.1925$. The part above $a$ is at most $0.00802\,F''(a)$. The part below is at most $\frac2\pi\frac a{24}\frac k{\sqrt{k^2-a^2}}\le0.0052$.

*Ball.* Let $\tilde F=2\kappa F$. Then $\tilde F(0)=0$, $\tilde F'(0)=2F(0)=\frac{2k^2}\pi$, $\int_0^k\tilde F=\frac{k^4}{9\pi}$. The Euler-Maclaurin formula at the integers gives the terms $\frac{k^4}{9\pi}-\frac{k^2}{6\pi}$, and an error at most $\max|S_2|\cdot\mathrm{TV}(\tilde F'')$, as $S_2(0)=0$ and $\tilde F''(k)=0$. With $\sigma=\kappa/k$, $\tilde F''=\frac{2k}\pi b(\sigma)$, $b=6\sigma\mathrm{arccosh}\frac1\sigma-4\arccos\sigma$. Its derivative $6\mathrm{arccosh}\frac1\sigma-2(1-\sigma^2)^{-1/2}$ decreases, so $b$ rises from $-2\pi$ to a maximum, less than $0.772$, and falls to $0$. Hence $\mathrm{TV}(\tilde F'')\le\frac{2k}\pi(2\pi+1.544)\le4.984\,k$, and $4.984\max|S_2|<0.0400$. $\square$

*Proof of Theorem \ref{thm.two}.* Let $d=\frac12k^{1/3}$ and split the second sum of (8) at $\kappa=k-d$. For $\kappa>k-d$ and $k$ large, Lemma \ref{lem.B} gives $\mathcal J_\kappa\le d$, and $f_\kappa=O(1)$ there, so $|\mathcal J_\kappa|=O(k^{1/3})$. These $O(k^{1/3})$ modes contribute $O(k^{2/3})$ on the disk and $O(k^{5/3})$ on the ball. For $\kappa\le k-d$ Lemmas \ref{lem.D} and \ref{lem.C} give
$$
\mathcal J_\kappa=-\frac w{12\pi}+\frac\pi2wS(\Phi_0)+O\Bigl(\frac1\kappa\Bigr)+O(q).
$$
On the disk $\sum_{\kappa\le k-d}q\le\int_0^{k-d}q\,d\kappa+q|_{\kappa=k-d}=O(k/d)+O(k/d^{2})=O(k^{2/3})$, and $\sum w=\int_0^kw\,d\kappa+O(k^{2/3})=\frac{\pi k}2+O(k^{2/3})$. The oscillating sum is $O(k^{2/3})$ by the bound (9) proved in Section \ref{sec.tail}. So the sum over the modes is $-\frac k{24}+O(k^{2/3})$, and Lemma \ref{lem.smooth} gives another $-\frac k{24}$. On the ball each error is multiplied by at most $2k$, $\sum2\kappa w=2k^2+O(k^{5/3})$, and both contributions are $-\frac{k^2}{6\pi}$. $\square$

# All large $k$ {#sec.tail}

The oscillating terms are bounded by the inequality of Kuzmin and Landau. The usual reference is [GK91, Section 2.1]. We need an explicit constant, and therefore state the inequality in the form that we use and prove it.

```{=latex}
\begin{lemma}[Kuzmin-Landau inequality]\label{lem.KL}
Let $0<\Delta\le\frac12$, let $F(1),\dots,F(N)$ be real, and let $g_n=F(n+1)-F(n)$ for $1\le n<N$. Suppose that the sequence $g_n$ is monotone and that for one integer $m$ all $g_n-m$ lie in $[\Delta,1-\Delta]$. Then
\[
\Bigl|\sum_{n=1}^Ne^{2\pi iF(n)}\Bigr|\le\cot\frac{\pi\Delta}2\le\frac2{\pi\Delta}.
\]
\end{lemma}
```

<!-- statement
id: lem.KL
label: PROVED
-->

*Proof of Lemma \ref{lem.KL}.* If $N=1$ the sum has modulus $1\le\cot\frac\pi4\le\cot\frac{\pi\Delta}2$. Let $N\ge2$. Subtracting $mn$ from $F(n)$ we may take $m=0$. Reversing the order of the terms replaces $g_n$ by $-g_{N-n}$, and complex conjugation then gives $g_{N-n}$, so we may take $g_n$ nondecreasing. Let $E_n=e^{2\pi iF(n)}$ and $C_n=(1-e^{2\pi ig_n})^{-1}=\frac12(1+i\cot\pi g_n)$. Then $E_n=(E_n-E_{n+1})C_n$ for $n<N$, and summation by parts gives
$$
\sum_{n=1}^NE_n=E_1C_1+\sum_{n=2}^{N-1}E_n(C_n-C_{n-1})+E_N(1-C_{N-1}).
$$
Here $|C_1|=\frac1{2\sin\pi g_1}$ and $|1-C_{N-1}|=\frac1{2\sin\pi g_{N-1}}$. As $\cot\pi g_n$ is nonincreasing, the numbers $|C_n-C_{n-1}|$ add up to $\frac12(\cot\pi g_1-\cot\pi g_{N-1})$. So the modulus of the sum is at most
$$
\frac12\Bigl(\frac1{\sin\pi g_1}+\cot\pi g_1\Bigr)+\frac12\Bigl(\frac1{\sin\pi g_{N-1}}-\cot\pi g_{N-1}\Bigr)=\frac12\cot\frac{\pi g_1}2+\frac12\tan\frac{\pi g_{N-1}}2\le\cot\frac{\pi\Delta}2 .
$$
The last inequality of the lemma is $\tan x\ge x$. $\square$

If $F$ is differentiable and $F'$ is monotone with values in $[m+\Delta,m+1-\Delta]$, then the increments $g_n=\int_n^{n+1}F'$ satisfy the hypotheses. If the terms are multiplied by nonnegative monotone weights, partial summation multiplies the bound by the largest weight.

```{=latex}
\begin{proposition}\label{prop.tail}
$R_1(k)<W_1(k)$ for all $k\ge K_0$, with $K_0=1620$ on the disk and $K_0=3850$ on the ball. More precisely $R_1-W_1\le-0.0147\,k$ on the disk and $R_1-W_1\le-0.0158\,k^2$ on the ball.
\end{proposition}
```

<!-- statement
id: prop.tail
label: PROVED
certificate: code/out/cert_tail.txt
-->

*Proof of Proposition \ref{prop.tail}.* Let $d=ak^{1/3}$ with $a^3k\le3.914(k-d)$, $W=w|_{\kappa=k-d}$, $D_2=d(2k-d)$, and let $\bar\mu=1$ on the disk and $\bar\mu=2k$ on the ball. In (8) we bound the following terms from above.

1. *Smooth part.* Lemma \ref{lem.smooth}, with $\mathrm{arccosh}y\le\log2y$.
2. *Turning zone* $\kappa>k-d$. By Lemma \ref{lem.B}, $\mathcal J_\kappa\le k-\kappa$. The numbers $k-\kappa$ are spaced by one in $(0,d)$, so their sum is at most $\frac12(d+\frac12)^2$. The contribution is at most $\bar\mu\,\frac12(d+\frac12)^2$.
3. *Terms* $-w/(12\pi)$ *for* $\kappa\le k-d$. The largest $\kappa$ exceeds $k-d-1$, and $w$ and $2\kappa w$ increase with $\kappa$. With $e=(d+1)/k$ the sums are at least $\frac{\pi k}2-k\arccos(1-e)$ on the disk and $2k^2-2k^2\sqrt{e(2-e)}$ on the ball.
4. *Terms* $0.0158/\kappa$. At most $0.0158(2+\log2k)$ and $0.0316\,k$.
5. *Error of Lemma \ref{lem.D}.* As $q=\kappa k^2/D^4$ increases with $\kappa$, the sum of $0.6625\,\mu_\kappa q$ is at most $0.6625\,\bar\mu\bigl(\frac{k^2}{2D_2}+\frac{k^3}{D_2^2}\bigr)$.
6. *Oscillating term.* From $S(v)=-\frac1{2\pi^2}\sum_{h\ge1}h^{-2}\cos2\pi hv$ the term is at most
$$
\frac1{4\pi}\sum_{h\ge1}\frac{A_h}{h^2},\qquad A_h=\Bigl|\sum_{\kappa\le k-d}\mu_\kappa w\,e^{4ihG}\Bigr| .
\tag{9}
$$
*The sums $A_h$.* Let $\alpha=\arccos(\kappa/k)$. As $\partial_\kappa G=-\alpha$, the phase $4hG/(2\pi)$ has derivative $-\frac{2h}\pi\alpha$ in $\kappa$, monotone with values in $(-h,0)$. It is equal to $-p$ at $\kappa_p=k\cos\frac{\pi p}{2h}$, $p=1,\dots,h$. Put $s_p=\sin\frac{\pi p}{2h}$ and $c_p=\lambda\sqrt{s_p/h}$ with a parameter $\lambda\in(0,1)$.

- The terms with $|\kappa-\kappa_p|\le c_p\sqrt k$ are at most $2c_p\sqrt k+1$ in number (at most $c_h\sqrt k+1$ for $p=h$) and are bounded by the largest weight.
- On the interval between the windows of $\kappa_{p+1}$ and $\kappa_p$, $1\le p<h$, the derivative of the phase is at a distance at least $\Delta=\frac{2h}\pi\frac{\min(c_p,c_{p+1})}{\sqrt k\,s_{p+1}}$ from the integers, since $|\partial_\kappa\alpha|=\frac1{k\sin\alpha}\ge\frac1{ks_{p+1}}$. Lemma \ref{lem.KL} bounds the exponential sum over the interval, and over each part of it, by $\frac2{\pi\Delta}$. (If $\Delta>\frac12$ the interval is empty.) Partial summation multiplies this by the largest weight, at most $\frac1{s_p}$ on the disk and $\frac{2k}{s_p}\cos\frac{\pi p}{2h}$ on the ball.
- On the last interval, from the window of $\kappa_1$ to $k-d$, let $E_n=e^{2\pi iF(n)}$, $n=1,\dots,N$, be the exponentials, $a_n$ the weights, which increase, and $g_n=F(n)-F(n+1)\in(0,1)$. Then $g_n$ decreases and, for $n<N$, $E_n=(E_{n+1}-E_n)c_n$ with $c_n=-\frac12+\frac i2\cot\pi g_n$ up to the sign of $i$. Sum by parts. The real parts, together with the last term $a_NE_N$, contribute at most $\frac{a_1}2+\frac{a_{N-1}-a_1}2+a_N-\frac{a_{N-1}}2=a_N\le\bar\mu W$. For the imaginary parts, consider first the indices with $g_n\le\frac12$, where $a_n\cot\pi g_n$ is nonnegative and increasing. They contribute at most $\bar\mu W\cot\pi g_{\min}\le\frac{\bar\mu W}{2h\alpha_{\min}}\le\frac{\bar\mu W^2}{2h}$, because $g_{\min}\ge\frac{2h}\pi\alpha_{\min}$ and $W=1/\sin\alpha_{\min}$. Where $g_n\ge\frac12$, let $C=\cot\pi\Delta$ be the largest value of $|\cot\pi g_n|$, $\Delta=\frac{2h}\pi\frac{c_1}{\sqrt k\,s_1}$, let $a_0$ be the first weight, and let $a_{\rm mid}\le\bar\mu/\sin\frac\pi{4h}$ be the largest. The sequence $a_n\cot\pi g_n$ starts at a value at least $-a_0C$ and ends at a value at most $0$. Its decreasing steps add up to at most $C(a_{\rm mid}-a_0)$, so the moduli of its first and last values and its variation together add up to at most $2a_{\rm mid}C$, and the contribution is at most $a_{\rm mid}C\le\frac{a_{\rm mid}}{\pi\Delta}$.
- For $h>H$ we use $A_h\le\frac{\pi k}2$ on the disk (midpoint rule for a convex function) and $A_h\le2k^2$ on the ball (left sums of an increasing function).

*Uniformity in $h$.* For Theorem \ref{thm.two} we need these bounds with constants that do not depend on $h$. We claim that for a fixed $\lambda$ and $1\le h\le\frac14\sqrt k$
$$
A_h=O\Bigl(\bar\mu\Bigl(\sqrt{hk}+\frac{W^2}h+W\Bigr)\Bigr).
\tag{10}
$$
We have $s_p\ge\frac ph$, so $\sum_{p\le h}s_p^{-1/2}\le2h$ and $\sum_{p\le h}s_p^{-1}\le h(1+\log h)$. Also $s_{p+1}\le2s_p$ and $s_1\le\frac\pi{2h}$.

- *Windows.* From $s_p^{3/2}\ge h^{-3/2}\ge4(hk)^{-1/2}$ we get $c_p\sqrt k\le\frac14ks_p^2$. Hence $D^2\ge k^2s_p^2-2\kappa_pc_p\sqrt k-c_p^2k\ge\frac12k^2s_p^2$ in the window of $\kappa_p$, because $\frac12\cos x+\frac1{16}\sin^2x\le\frac12$, and the weights there are at most $\sqrt2\,\bar\mu/s_p$. The windows contribute at most $\sqrt2\,\bar\mu\sum_p(2c_p\sqrt k+1)/s_p=O(\bar\mu(\sqrt{hk}+h\log2h))$, and $h\log2h=O(\sqrt{hk})$ in this range of $h$.
- *Intervals.* Here $\frac1{\Delta s_p}=\frac{\pi\sqrt k\,s_{p+1}}{2\lambda\sqrt h\,s_p^{3/2}}\le\frac{\pi\sqrt k}{\lambda\sqrt{hs_p}}$, and the sum over $p$ is $O(\sqrt{hk})$.
- *Last interval.* Here $a_{\rm mid}=O(\bar\mu h)$ and $\frac1\Delta=\frac{\pi\sqrt{ks_1}}{2\lambda\sqrt h}=O(\sqrt k/h)$, so the contribution is $O(\bar\mu(W^2/h+W+\sqrt k))$.

This proves (10). For $h>\frac14\sqrt k$ we use $A_h=O(\bar\mu k)$. As $W=O(k^{1/3})$,
$$
\sum_{h\ge1}\frac{A_h}{h^2}=O\bigl(\bar\mu(\sqrt k+W^2+W)\bigr)+O\Bigl(\bar\mu k\sum_{h>\sqrt k/4}\frac1{h^2}\Bigr)=O(\bar\mu k^{2/3}).
$$
This is the bound used for Theorem \ref{thm.two}. It holds for every $d$ equal to a fixed multiple of $k^{1/3}$.

*Monotonicity.* Divide the sum of the six bounds by $k$ (disk) or $k^2$ (ball). For fixed $a,\lambda,H$ and $k\ge K_0$ every quotient is nonincreasing in $k$. For 1 and 4 this is clear. For 3 it holds because $e$ decreases. For 2 the quotient is a multiple of $(d+\frac12)^2/k$, and for 5 one has $\frac k{D_2}=(2ak^{1/3}-a^2k^{-1/3})^{-1}$. In 6 the quantities $W/k$, $W^2/k$ and $k^{-1/2}$ decrease. The largest weight of a window is $w$ or $2\kappa w$ at $\kappa=\min(\kappa_p+c_p\sqrt k,\,k-d)$, that is, the smaller of its values at the two points. After multiplication by $k^{-1/2}$ (and by $k^{-1}$ on the ball) each of the two is decreasing: the first because $\kappa/k$ decreases, the second because $W^2/k=\frac{k^{-1/3}}{a(2-ak^{-2/3})}$ and, on the ball, $\frac{W^2-1}k=\frac{(1-\epsilon)^2k^{-1/3}}{a(2-\epsilon)}$ with $\epsilon=ak^{-2/3}<0.003$ decrease. It is therefore enough to evaluate the bound at $k=K_0$. In interval arithmetic, with $a=0.6$, $\lambda=0.9$ and $H=38$, the values are as follows.

| | 1 smooth | 2 turning | 3 | 4 | 5 error | 6 oscillation | sum |
|---------------|----------|----------|----------|----------|----------|----------|--------------|
| disk | $-0.04163$ | $0.01758$ | $-0.03902$ | $0.00010$ | $0.02690$ | $0.02128$ | $\le-0.014795$ |
| ball | $-0.05304$ | $0.02548$ | $-0.04915$ | $0.00001$ | $0.03902$ | $0.02187$ | $\le-0.015821$ |

: The six bounds at $k=K_0$ ($1620$ on the disk, $3850$ on the ball), each divided by $k$ on the disk and by $k^2$ on the ball, and their sum.

Both sums are negative, so by the monotonicity above $R_1(k)<W_1(k)$ for every $k\ge K_0$. $\square$


# Bounded $k$ {#sec.cert}

```{=latex}
\begin{proposition}[Computer-assisted]\label{prop.cert}
$R_1(k)<W_1(k)$ for $0<k\le1620$ on the disk and for $0<k\le3850$ on the ball.
\end{proposition}
```

<!-- statement
id: prop.cert
label: PROVED
certificate: code/out/cert_mitbag_O2.txt
-->

The proof of Proposition \ref{prop.cert} is a computation by one C99 program with outward rounding; its only extension to the language is the 128-bit integer type of the compiler, used for exact integer sums. All operations are binary64 additions, subtractions, multiplications and divisions, rounded to nearest, and each result $x$ is widened by $2^{-52}|x|+10^{-300}$. Square roots and arctangents are enclosed by the program from these operations. No library function, square root instruction or fused operation is used. Two methods cover the range.

**Roots, for $k\le260$ (disk) and $k\le600$ (ball).** The quotient $\rho_\kappa=J_{\kappa+1/2}(x)/J_{\kappa-1/2}(x)$ satisfies $\rho_\kappa=\bigl(\frac{2\kappa+1}x-\rho_{\kappa+1}\bigr)^{-1}$, and $0<\rho_\kappa<1$ for $\kappa\ge x$ by Lemma \ref{lem.A}. Downward recurrence from $\rho\in[0,1]$ at an index at least $2x$ gives enclosures for all modes at once. The number $n_-$ of indices $\kappa'\ge\kappa$ with $\rho_{\kappa'}<0$ determines the number of roots of the mode $\kappa$ below $x$: it is $2n_--1$, $2n_-$ or $2n_-+1$ according as $\rho_\kappa<-1$, $|\rho_\kappa|<1$ or $\rho_\kappa>1$. To see this, let $Z_\nu$ be the number of zeros of $J_\nu$ in $(0,x)$, where $x$ is not a zero. These zeros are simple, so $J_\nu(x)$ has the sign $(-1)^{Z_\nu}$, and by interlacing $Z_\nu-Z_{\nu+1}\in\{0,1\}$. So $\rho_{\kappa'}<0$ exactly when $Z_{\kappa'-1/2}-Z_{\kappa'+1/2}=1$, and as $Z_\nu=0$ for large $\nu$, $n_-=Z_{\kappa-1/2}$. Next, $\rho=\rho_\kappa$ satisfies $\rho'=1-\frac{2\kappa}x\rho+\rho^2$, which is $2\mp\frac{2\kappa}x>0$ where $\rho=\pm1$ and $x>\kappa$, so $\rho$ takes each of the values $\pm1$ at most once between consecutive poles. It rises from $0$ to $+\infty$ up to the first zero of $J_{\kappa-1/2}$, and goes from $-\infty$ to $+\infty$ between consecutive zeros. This gives one root before the first zero and two between consecutive zeros, and the three cases follow. In this way each root is replaced by a certified lower bound on the grid $2^{-28}\mathbb Z$, about $10^{-9}$ below it. Replacing roots by lower bounds increases $R_1$. Between consecutive lower bounds the resulting majorant is linear, with exact integer coefficients, and is compared with the convex function $W_1$ through a tangent line.

**Lemmas, for $250\le k\le1620$ (disk) and $590\le k\le3850$ (ball).** At each point of a grid the program sums over the modes the smaller of the two bounds that Lemma \ref{lem.D} gives, with $S(\Phi_0)$ and with $S\le\frac1{24}$, together with Lemma \ref{lem.C}, and Lemma \ref{lem.B} where it applies and is smaller. It adds the smooth part from Lemma \ref{lem.smooth}. Since $R_1$ is convex, on a cell of length $\ell$ the difference $R_1-W_1$ exceeds the larger of its values at the ends by at most $\frac{\ell^2}8\max W_1''$, and this is added.

| domain | range | method | certified margin |
|----------|--------------|----------------------------------|--------------------------------|
| disk | $(0,260]$ | 16,895 roots | $(W_1-R_1)/k\ge0.038543$ |
| disk | $[250,400]$ | step $0.25$ | $(W_1-R_1)/k\ge0.011553$ |
| disk | $[400,1620]$ | step $0.5$ | $(W_1-R_1)/k\ge0.010030$ |
| ball | $(0,600]$ | 89,808 roots, 30,558,688 with multiplicity | $(W_1-R_1)/k^2\ge0.044675$ |
| ball | $[590,900]$ | step $0.25$ | $(W_1-R_1)/k^2\ge0.007250$ |
| ball | $[900,2000]$ | step $0.5$ | $(W_1-R_1)/k^2\ge0.008985$ |
| ball | $[2000,3850]$ | step $0.75$ | $(W_1-R_1)/k^2\ge0.011726$ |

: Certified margins on each range of $k$, by domain and method.

For comparison, the two-term law gives the values $\frac1{12}=0.0833$ and $\frac1{3\pi}=0.1061$ in the limit. The margins on the grids are smaller because they contain the errors of the lemmas.

*Proof of Theorem \ref{thm.main}.* Propositions \ref{prop.tail} and \ref{prop.cert}. $\square$

*Proof of Corollary \ref{cor.sums}.* For every $k$, $\sum_{j\le n}(k-\lambda_j)\le R_1(k)<W_1(k)$, so $\sum_{j\le n}\lambda_j>nk-W_1(k)$. Take $k$ with $W_0(k)=n$. $\square$

# Oscillation of the count {#sec.osc}

*Proof of Theorem \ref{thm.osc}.* We write the proof for the ball; the changes for the disk are given at the end. Let $E=N-W_0$, let $\chi\ge0$ be a smooth function, not identically zero, supported in $(1,2)$, and let $\chi_K(k)=\chi(k/K)$. By Theorem \ref{thm.two}, $\int_0^kE=O(k^2)$, so
$$
\int E\chi_K\,dk=-\int(R_1-W_1)\chi_K'\,dk=O(K^2).
\tag{11}
$$
We shall prove that for some $c>0$ and all large $K$
$$
\int|E|\chi_K\,dk\ge cK^{5/2}.
\tag{12}
$$
Suppose $E\le\eta k^{3/2}$ for all large $k$. Then $\int|E|\chi_K=2\int E_+\chi_K-\int E\chi_K\le C\eta K^{5/2}+O(K^2)$, with $C$ depending on $\chi$ only. This contradicts (12) if $\eta$ is small. So $\limsup E/k^{3/2}>0$, and the same argument with $-E$ gives the other statement.

**Proof of (12).** Let $\omega=4\sqrt2$ and $I=\int E\chi_Ke^{i\omega k}dk$. It is enough to show $|I|\ge cK^{5/2}$. Decompose $N=\sum_{\kappa<k}2\kappa(f_\kappa'+\mathcal J_\kappa')$.

*Smooth part.* By Lemma \ref{lem.smooth} the antiderivative of $\sum2\kappa f'_\kappa-W_0$ is $-\frac{k^2}{6\pi}+O(k)$. Integrating by parts, and back again for the term $k^2$, we see that this part contributes $O(K^2)$.

*Reduction of $\mathcal J_\kappa'$.* We have $\mathcal J_\kappa'=\frac12-\{\Phi\}+\frac2\pi\varepsilon$ and $\Phi=\Phi_0+\frac2\pi\varepsilon$, where $\Phi_0=\frac2\pi G-\frac12$. We claim that replacing $\mathcal J_\kappa'$ by $\frac12-\{\Phi_0\}$ costs $O(\kappa^{1/3})$ in $L^1(\kappa,2K)$. On $\kappa<k<\kappa+\kappa^{1/3}$ both functions are bounded. Beyond it Lemma \ref{lem.eps} gives $|\Phi-\Phi_0|\le\delta(k)=C\kappa k/D^3$, which is decreasing with $\int\delta=O(\kappa/D)=O(\kappa^{1/3})$ at the lower end. The floors of $\Phi$ and $\Phi_0$ differ only where $\Phi_0$ is within $\delta$ of an integer. Let $I_m$ be the interval on which $m\le\Phi_0\le m+1$. As $\Phi_0$ is convex and increasing, the lengths $|I_m|$ decrease; at first they are $O(\kappa^{1/3})$. On $I_m$ the slope of $\Phi_0$ is at least $1/|I_{m-1}|$ and $\delta$ is at most its value at the left end, so the part of $I_m$ where $\Phi_0$ is within $\delta$ of $m$ or $m+1$ has length at most $2\int_{I_{m-1}}\delta$. The measure of the whole set is therefore $O(\kappa^{1/3}+\int\delta)$. Summation with weights $2\kappa$ gives a total error $O(K^{7/3})$.

*Fourier series.* Write $\frac12-\{v\}=\sum_{h\ge1}\frac{\sin2\pi hv}{\pi h}$ and truncate at $h\le K$. The error is $O(\min(1,\frac1{K\|v\|}))$, with $\|v\|$ the distance to the integers, so by the same count of lengths it costs $O(\kappa^{1/3}+\log K)$ in each mode and $O(K^{7/3})$ in total. As $\sin2\pi h\Phi_0=(-1)^h\sin4hG$, there remain the integrals
$$
\frac{2\kappa}{\pi h}\int_\kappa^\infty\chi_K(k)\,e^{i(\omega k\pm4hG(k))}dk,\qquad 1\le h\le K,\quad\kappa<2K .
$$
The phase has derivative $\omega\pm4h\sin\alpha$, where $\cos\alpha=\kappa/k$, and second derivative $\pm4h\kappa^2/(k^2D)$. With the sign $+$ the derivative is at least $\omega$ and is monotone, so the integral is $O(1)$, and these terms contribute $O(K^2\log K)$ in all. From now on the sign is $-$.

*Large $h$.* Let $h\ge3$. Where $h\sin\alpha\ge2$ the derivative is monotone and at most $\omega-8<0$, so this part of the integral is $O(1)$. Where $h\sin\alpha<2$ we have $D<\frac{2k}h$ and $\cos\alpha\ge0.74$, so the second derivative is at least $ch^2/K$ in absolute value, and van der Corput's second derivative test gives $O(\sqrt K/h)$. Hence the terms with $h\ge H_0$ contribute at most $C\bigl(K^{5/2}/H_0+K^2\log K\bigr)$, with $C$ independent of $H_0$.

*Fixed $h<H_0$.* For $h=1$ the derivative is at least $\omega-4$, and the contribution is $O(K^2)$. For $h\ge2$ there is one stationary point, $\sin\alpha_h=\sqrt2/h$, $k_h=\kappa/\cos\alpha_h$. Since $G=k\sin\alpha-\kappa\alpha$, the phase there is $4h\alpha_h\kappa$. After the change of variable $k=\kappa y$ stationary phase gives
$$
\int=C_h\sqrt\kappa\,\chi\Bigl(\frac{\kappa}{K\cos\alpha_h}\Bigr)e^{4ih\alpha_h\kappa}+O(1),\qquad C_h\ne0 .
$$
Now sum over $\kappa$ with the weight $2\kappa$. If $4h\alpha_h\notin2\pi\mathbb Z$, the geometric sums $\sum e^{4ih\alpha_h\kappa}$ are bounded, and partial summation gives $O(K^{3/2})$, plus $O(K^2)$ from the remainder. If $4h\alpha_h=2\pi p$, then $1\le p\le h$ and $h\sin\frac{\pi p}{2h}=\sqrt2$. For $p\ge2$ the left side is at least $p\ge2$, by $\sin x\ge\frac{2x}\pi$. For $p=1$ it is strictly increasing in $h$ and equals $\sqrt2$ at $h=2$. So the only coherent term is $h=2$, $\alpha_2=\frac\pi4$, with $e^{2\pi i\kappa}=1$. It contributes
$$
\frac{C_2}{2\pi}\sum_{\kappa}2\kappa^{3/2}\chi\Bigl(\frac{\sqrt2\kappa}K\Bigr)\cdot\Bigl(-\frac1{2i}\Bigr)=c_0K^{5/2}(1+o(1)),\qquad c_0\ne0 .
$$
Choose $H_0$ with $C/H_0\le\frac14|c_0|$ and let $K\to\infty$: $|I|\ge\frac12|c_0|K^{5/2}$.

**The disk.** The weights are $1$ instead of $2\kappa$, and all orders in $K$ are lower by one: the errors are $O(K^{4/3})$ and $O(K\log K)$ and the main term has order $K^{3/2}$. In the coherent term $e^{2\pi i\kappa}=-1$ for every half-integer $\kappa$, so again no cancellation occurs. $\square$

The formula of stationary phase gives the coherent component of $N-W_0$ explicitly. It is $\sqrt2c\,k^{3/2}\sin(4\sqrt2k+\frac\pi4)$ on the ball and $-c\,k^{1/2}\sin(4\sqrt2k+\frac\pi4)$ on the disk, with $c=\frac1{2\pi}\sqrt{\frac{\pi}{4\sqrt2}}=0.1186\ldots$.

**Two numerical examples.** The program of Section \ref{sec.cert} also certifies values of $N$ on both sides: on the disk $N(9.41288)=24$, where $N-W_0\ge1.849$, and $N(12.31594)=36$, where $N-W_0\le-1.920$. On the ball $N(11.84879)=248$, where $N-W_0\ge12.663$, and $N(12.9016)=282$, where $N-W_0\le-21.807$.

# The critical order {#sec.gamma}

*Proof of Theorem \ref{thm.gamma}.* **Lower bounds.** It is enough to find one $k$ with $R_\gamma(k)>W_\gamma(k)$ for $\gamma=0.653$ on the disk and $\gamma=0.5$ on the ball; by monotonicity in $\gamma$ the inequality then fails for all smaller orders. We enclose roots by sign changes of $J_{\kappa-1/2}^2-J_{\kappa+1/2}^2$, evaluated by power series in interval arithmetic. A root that was not found would only increase $R_\gamma$. On the disk $R_{0.653}/W_{0.653}\ge1.0000098$ at $k=5.1666$. On the ball $R_{0.5}/W_{0.5}\ge1.0000293$ at $k=24.66$.

**Upper bounds.** We write the disk first. Let $M=R_1-W_1=-\frac t{12}+O(1+t^{2/3})$ and $E=M'=N-W_0$. As $N$ is nondecreasing, $\ell N(k)\le R_1(k+\ell)-R_1(k)$ and $\ell N(k)\ge R_1(k)-R_1(k-\ell)$. With $\ell=k^{-1/6}$ this gives $E(k)=O(\ell k+k^{2/3}/\ell)=O(k^{5/6})$. Now
$$
R_\gamma(k)-W_\gamma(k)=\gamma\int_0^k(k-t)^{\gamma-1}E(t)\,dt .
$$
The part over $(k-\ell,k)$ is $O(\ell^\gamma k^{5/6})=O(k^{(5-\gamma)/6})$. In the part over $(0,k-\ell)$ integrate by parts. The term $-\frac t{12}$ of $M$ gives $-\frac1{12}(k^\gamma-\ell^\gamma)$ and the term $O(t^{2/3})$ gives $O(\ell^{\gamma-1}k^{2/3})=O(k^{(5-\gamma)/6})$. As $\frac{5-\gamma}6<\gamma$ for $\gamma>\frac57$, and all constants are uniform for $\gamma\in[0.8,1]$, there is $K$ such that $R_\gamma<W_\gamma$ for $k\ge K$ and $\gamma\in[0.8,1]$. For $k\le\lambda_1$ we have $R_\gamma=0$. On the compact interval $[\lambda_1,K]$ the function $W_\gamma-R_\gamma$ is continuous in $(k,\gamma)$ and, by Theorem \ref{thm.main}, positive at $\gamma=1$, so it is positive for $\gamma$ close to $1$. On the ball $M=-\frac{t^2}{3\pi}+O(t^{5/3})$, $E=O(k^{11/6})$, the main term is $-\frac{2}{3\pi(\gamma+1)}k^{\gamma+1}$ and the errors are $O(k^{(11-\gamma)/6})$, again smaller for $\gamma>\frac57$. $\square$

The proof gives no numerical upper bound for $\gamma_*$, because the constants in the last argument are not computed.

# Concluding remarks {#sec.concl}

For the disk and the ball the Weyl term bounds the first Riesz mean of the positive bag spectrum from above, with a deficit of exact order $k$ and $k^2$, although it does not bound the counting function. The oscillation of the count has at least the order $k^{1/2}$ in dimension two and $k^{3/2}$ in dimension three, that of the family of inscribed squares, and is lost after one integration. The method depends on separation of variables, and the results are for these two domains only.

# Code and data {#sec.code .unnumbered}

The programs are in the directory `code`, distributed with the source of this paper. The file `cert_mitbag.c` proves Proposition \ref{prop.cert} and the numerical examples of Section \ref{sec.osc}, `cert_tail.py` evaluates the table of Section \ref{sec.tail}, and `cert_riesz_ratio.py` proves the lower bounds of Theorem \ref{thm.gamma}. The last two use the interval type of the library mpmath. Two further scripts test the lemmas in floating point and are not part of the proofs. Compiled without optimisation and with optimisation level 2, `cert_mitbag.c` gives byte-identical output. The script `run_all.sh` runs everything in about ten seconds on eight processor cores. The SHA-256 sum of the output of `cert_mitbag.c` is

`bdb6f60883586ffc92942707b2acb785f8dc252f43740432ccba0f818ef59a6e`.

The code and data are archived at https://github.com/mik-tf/mit-bag-dirac-riesz-polya (DOI: 10.5281/zenodo.25571375).

# Use of AI {#sec.ai .unnumbered}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for exploratory computation, derivations, code, checks, literature search and drafting.

# References {#sec.refs .unnumbered}

[AL78] M. Aizenman and E. H. Lieb, *On semi-classical bounds for eigenvalues of Schrödinger operators*, Phys. Lett. A 66 (1978), no. 6, 427-429. https://doi.org/10.1016/0375-9601(78)90385-7

[ALMR19] N. Arrizabalaga, L. Le Treust, A. Mas and N. Raymond, *The MIT bag model as an infinite mass limit*, J. Éc. polytech. Math. 6 (2019), 329-365. https://doi.org/10.5802/jep.95

[ALR17] N. Arrizabalaga, L. Le Treust and N. Raymond, *On the MIT bag model in the non-relativistic limit*, Comm. Math. Phys. 354 (2017), no. 2, 641-669. https://doi.org/10.1007/s00220-017-2916-8

[Ber72] F. A. Berezin, *Covariant and contravariant symbols of operators*, Izv. Akad. Nauk SSSR Ser. Mat. 36 (1972), 1134-1167; English translation in Math. USSR Izv. 6 (1972), 1117-1151. https://doi.org/10.1070/IM1972v006n05ABEH001913

[BFSV17] R. D. Benguria, S. Fournais, E. Stockmeyer and H. Van Den Bosch, *Spectral gaps of Dirac operators describing graphene quantum dots*, Math. Phys. Anal. Geom. 20 (2017), no. 2, article 11. https://doi.org/10.1007/s11040-017-9242-4

[BKMP26] B. Benhellal, N. Körner, D. Machado and K. Pankrashkin, *MIT bag model and infinite mass limit in non-smooth domains*, preprint (2026). https://arxiv.org/abs/2609.08791

[BM87] M. V. Berry and R. J. Mondragon, *Neutrino billiards: time-reversal symmetry-breaking without magnetic fields*, Proc. R. Soc. Lond. A 412 (1987), no. 1842, 53-74. https://doi.org/10.1098/rspa.1987.0080

[CJJTW74] A. Chodos, R. L. Jaffe, K. Johnson, C. B. Thorn and V. F. Weisskopf, *New extended model of hadrons*, Phys. Rev. D 9 (1974), no. 12, 3471-3495. https://doi.org/10.1103/PhysRevD.9.3471

[FLPS23] N. Filonov, M. Levitin, I. Polterovich and D. A. Sher, *Pólya's conjecture for Euclidean balls*, Invent. Math. 234 (2023), no. 1, 129-169. https://doi.org/10.1007/s00222-023-01198-1

[GK91] S. W. Graham and G. Kolesnik, *Van der Corput's Method of Exponential Sums*, London Mathematical Society Lecture Note Series 126, Cambridge University Press, 1991. https://doi.org/10.1017/CBO9780511661976

[KLS26] D. Krejčiřík, V. Lotoreichik and R. Sannipoli, *The square is the optimal Dirac rectangle*, preprint (2026). https://arxiv.org/abs/2612.22194

[LO19] V. Lotoreichik and T. Ourmières-Bonafos, *A sharp upper bound on the spectral gap for graphene quantum dots*, Math. Phys. Anal. Geom. 22 (2019), no. 2, article 13. https://doi.org/10.1007/s11040-019-9310-z

[LY83] P. Li and S. T. Yau, *On the Schrödinger equation and the eigenvalue problem*, Comm. Math. Phys. 88 (1983), no. 3, 309-318. https://doi.org/10.1007/BF01213210

[Mad94] J. Madsen, *Shell model versus liquid drop model for strangelets*, Phys. Rev. D 50 (1994), no. 5, 3328-3331. https://doi.org/10.1103/PhysRevD.50.3328

[WRA11] J. Wurm, K. Richter and İ. Adagideli, *Edge effects in graphene nanostructures: from multiple reflection expansion to density of states*, Phys. Rev. B 84 (2011), no. 7, 075468. https://doi.org/10.1103/PhysRevB.84.075468

[Zha26] Yitian Zhang, *Upper bounds for the number of zeros of Dirac eigenspinors on planar domains with infinite mass boundary conditions*, preprint (2026). https://arxiv.org/abs/2611.35629
