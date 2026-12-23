---
title: 'Counting the notes of a quark bag: an introduction to MIT bag Dirac eigenvalues on the disk and the ball'
description: "An introduction, in words, to a sharp averaged inequality for the energy levels of a massless particle confined to a disk or a ball, and to the oscillation that makes the average necessary."
author: "Michaël Perreault"
date: "2026-12-23"
format: "article"
toc: false
header_footer_policy: "all"
footer: "© 2026 Michaël Perreault · CC BY 4.0"
pageof: true
date_footer: "YYYY-MM-DD"
header_title: "Counting the notes of a quark bag"
---

**Abstract.** This companion introduction to the research paper *Riesz means and counting functions of the massless MIT bag Dirac operator on the disk and the ball* [Per26], by the same author, explains in words how the energy levels of a massless particle in a disk or a ball are counted, why the count goes above and below its expected value, and why an averaged version stays below it. The paper has the proofs and the code.

**Keywords.** Dirac operator, MIT bag model, counting function, Riesz means, Pólya conjecture, Bessel functions.

*Version 1.0.1, 2026-12-23. DOI: [10.5281/zenodo.25571375](https://doi.org/10.5281/zenodo.25571375). CC BY 4.0.*

# The objects, in words {#objects}

**A drum.** A drum has a list of pure notes. Fix a pitch $k$ and count the notes below it. In 1911 Hermann Weyl showed that for high pitch this count depends, to first order, on the size of the drum and not on its shape. For the usual drum equation in the plane the count is close to $\frac{\text{area}}{4\pi}k^2$. We call such a formula the **Weyl term**.

George Pólya conjectured that for a drum with a fixed edge the Weyl term is always an upper bound: the count never exceeds it, at any pitch. This is known for the disk and for balls [FLPS23], and is open for general shapes.

**A bag.** In the 1970s physicists at MIT proposed a simple picture of a proton: quarks moving freely inside a bag that they cannot leave [CJJTW74]. A quark is a relativistic particle, so its waves obey the Dirac equation instead of the drum equation. Such a wave has several components, and the wall of the bag does not force them to vanish. It ties them to each other, so that nothing flows out. The two-dimensional version of the same wall appears in models of small flakes of graphene.

A bag also has a list of notes, its energy levels. They come in pairs, one positive and one negative of the same size, and we count the positive ones. This paper takes a massless particle and the two shapes where the levels can be written down: a disk and a ball of radius one. On the disk they are the positive numbers $r$ where two neighbouring Bessel functions have the same size,
$$
J_n(r)^2=J_{n+1}(r)^2,\qquad n=0,1,2,\dots
$$
The lowest is $r=1.4347$. On the ball the rule is similar and the lowest level is $2.0428$. There each level comes several times over: a level of the family numbered $\kappa$ counts $2\kappa$ times.

**The question.** Write $N(k)$ for the number of positive levels below $k$. The Weyl term is $\frac{k^2}4$ on the disk and $\frac{4k^3}{9\pi}$ on the ball. Is it an upper bound, as for the drum?

# The count itself has no preferred side {#count}

The answer is no, and it is no in both directions.

On the disk, just above $k=9.41$ there are $24$ levels while the Weyl term is about $22.15$. The count is ahead. At $k=12.31594$ there are $36$ levels while the Weyl term is about $37.92$. The count is behind. On the ball the count is ahead by more than $12$ near $k=11.85$, and behind by more than $21$ near $k=12.90$.

The paper proves that this never settles down. As $k$ grows the count goes ahead of the Weyl term and falls behind it again and again, by amounts that grow at least like $\sqrt k$ on the disk and $k^{3/2}$ on the ball.

The proof finds the cause in a square. Think of the wave as a billiard ball in a round table. Some paths close up after a few bounces, and one of them is the square drawn inside the circle, of length $4\sqrt2$. All the squares obtained by turning this one have the same length, so their contributions add up instead of cancelling. The result is a regular beat in the count, and the paper isolates this one beat from all the others and shows that it does not vanish. A quantity with a beat of growing size and mean zero must be large on both sides.

# On average the Weyl term wins {#results}

The repair is to average. Instead of the count at the single pitch $k$, add up the count over all pitches from $0$ to $k$. The same number can be found in another way: each level $r$ below $k$ contributes its distance $k-r$. This sum is called the **first Riesz mean**, $R_1(k)$. The Weyl term, averaged in the same way, is $\frac{k^3}{12}$ on the disk and $\frac{k^4}{9\pi}$ on the ball.

**Theorem.** *On the disk and on the ball, the first Riesz mean is below the averaged Weyl term for every $k>0$.*

For drums of any shape this kind of inequality is a classical theorem of Berezin [Ber72]. His argument extends a wave by zero outside the drum. A bag wave does not vanish at the wall, so the extended wave has a jump, and the argument does not apply as it stands. The paper uses another route, which works only because the levels are explicit.

The theorem can be said without any average. Add the first $n$ levels on the disk. The sum is always more than $\frac43n^{3/2}$. For $n=1$ this says that the lowest level is above $1.3333$, and it is $1.4347$. On the ball there is a similar bound of order $n^{4/3}$.

The paper also finds the size of the gap. For large $k$ it is close to $\frac k{12}$ on the disk and $\frac{k^2}{3\pi}$ on the ball. This is small compared with $\frac{k^3}{12}$ and $\frac{k^4}{9\pi}$. A term proportional to the length of the boundary, which the averaged count of a drum does have, is absent here. The picture below shows the gap, divided by $k$ on the disk and by $k^2$ on the ball.

\begin{figure}[H]
\centering
\includegraphics[width=\linewidth]{../figures/riesz_gap.pdf}
\caption{The gap between the averaged Weyl term and the first Riesz mean, divided by $k$ (disk, left) and by $k^2$ (ball, right). The dashed lines are the limits $1/12$ and $1/(3\pi)$ proved in the paper. Drawn from levels computed in floating point, as an illustration.}
\end{figure}

**How much averaging is needed?** There is a scale of averages, with an order $\gamma$: order $0$ is the count itself and order $1$ is the first Riesz mean. Once the inequality holds at one order it holds at all higher ones. So there is a **critical order** where it starts to hold. The paper shows that it lies strictly below $1$ on both shapes, at $0.653$ or more on the disk and at $0.5$ or more on the ball. Its exact value is not known.

# How the proof goes {#proof}

**One family at a time.** The levels split into families, one for each value of the angular momentum. Within a family the levels are nearly evenly spaced on a suitable scale, like the marks on a ruler. The paper follows an angle that turns steadily and passes a mark at each level. This gives the contribution of one family as a smooth part, a small sawtooth part, and an error with an explicit bound.

**All families together.** The smooth parts add up to the averaged Weyl term minus the gap. The sawtooth parts could add up to something large if they were all in step. They are not, and an old inequality of Kuzmin and Landau on sums of rotating arrows shows that they mostly cancel. With explicit constants this proves the theorem for all $k$ above $1620$ on the disk and above $3850$ on the ball.

**The rest by computer.** Below these values a program checks the inequality. It does not trust rounded numbers: every step carries an interval that is guaranteed to contain the true value, and the program covers whole ranges of $k$ and not only sample points. The program is short, public, and runs in seconds.

# What stays open {#open}

The proof needs explicit levels, so it does not decide whether the averaged inequality holds for a bag of any other shape. For the critical order the paper gives a lower bound and shows that the value is below $1$, without a number for the upper bound. Particles with mass are outside its scope: only the massless case is treated.

# Use of AI {-}

Claude (Anthropic) and Gemini (Google) were used in December 2026, under the author's direction, for drafting, figures and checks.

# Read the research paper {-}

The statements, the proofs, the constants and the code are in the preprint *Riesz means and counting functions of the massless MIT bag Dirac operator on the disk and the ball* [Per26].

# References {-}

[Ber72] F. A. Berezin, *Covariant and contravariant symbols of operators*, Math. USSR Izv. 6 (1972), 1117-1151. https://doi.org/10.1070/IM1972v006n05ABEH001913

[CJJTW74] A. Chodos, R. L. Jaffe, K. Johnson, C. B. Thorn and V. F. Weisskopf, *New extended model of hadrons*, Phys. Rev. D 9 (1974), 3471-3495. https://doi.org/10.1103/PhysRevD.9.3471

[FLPS23] N. Filonov, M. Levitin, I. Polterovich and D. A. Sher, *Pólya's conjecture for Euclidean balls*, Invent. Math. 234 (2023), 129-169. https://doi.org/10.1007/s00222-023-01198-1

[Per26] M. Perreault, *Riesz means and counting functions of the massless MIT bag Dirac operator on the disk and the ball*, Preprint, 2026.
