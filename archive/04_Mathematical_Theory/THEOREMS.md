# Conditioning on realised change: what a constant ratio can and cannot produce

**Model (constant ratio).** For pair $i$ of species, $V>0$ is the accumulated variance of the shared change (rate times divergence), with any distribution $G$ such that $E\sqrt V<\infty$. Given $V$, the shared change is $U\sim N(0,V)$. The variance $s^2$ among the $\nu+1$ parts satisfies $\nu s^2/(\rho V)\sim\chi^2_\nu$, independent of $U$. The ratio $\rho$ is the same for every pair. Write $m(u)=E[V\mid U=u]$, so that $E[s^2\mid U=u]=\rho\,m(u)$.

## Known ingredients
For the density $f$ of $U$, $m(u)f(u)=\int_u^\infty t f(t)\,dt$. Hence $f(u)=\frac{C}{m(u)}\exp\left(-\int_0^u \frac{t}{m(t)}dt\right)$. This is standard: Cambanis, Fotopoulos & He (2000) give it for scale mixtures in any dimension, with credit to earlier authors; $m$ is also the Stein kernel of a variance mixture. An even density is a normal variance mixture exactly when $f(\sqrt x)$ is completely monotone (Andrews & Mallows 1974).

## Theorem 1. Which curves can a constant ratio produce?
Let $m:[0,\infty)\to(0,\infty)$ be continuous, and put
$$H(x)=\exp\left(-\frac12\int_0^x\frac{ds}{m(\sqrt s)}\right).$$
Then $m(u)=E[V\mid U=u]$ for some $G$ with $E\sqrt V<\infty$ **if and only if** $H$ is completely monotone and $H(x)\to0$ as $x\to\infty$. $G$ is then unique.

*Proof.* ($\Rightarrow$) Let $K(u)=\int_u^\infty t f(t)\,dt=m(u)f(u)$. It is finite because $E|U|<\infty$, and $K(\infty)=0$. Since $K'(u)=-uf(u)=-\frac{u}{m(u)}K(u)$, we get $K(u)=K(0)H(u^2)$ after substituting $s=t^2$. So $H(\infty)=0$. Also
$$K(u)=(2\pi)^{-1/2}\int \sqrt v\,e^{-u^2/2v}\,dG(v),$$
so $H(x)$ is a mixture of exponentials $e^{-x/2v}$ and is completely monotone.

($\Leftarrow$) By Bernstein's theorem $H(x)=\int e^{-x\lambda}dQ(\lambda)$ with $Q$ a probability measure, because $H(0)=1$. $Q$ has no mass at $0$ because $H(\infty)=0$. Put $v=1/(2\lambda)$ and $dG(v)\propto v^{-1/2}dQ$. This measure is finite when $\int\lambda^{1/2}dQ<\infty$, which holds because $\int\lambda\,dQ=-H'(0^+)=1/(2m(0))<\infty$. After normalising, $E\sqrt V=1/\int v^{-1/2}dQ<\infty$ and $K(u)\propto H(u^2)$. Then $E[V\mid u]=K/f=-uK/K'=m(u)$. Uniqueness follows from uniqueness of Laplace transforms. $\blacksquare$

## Corollary 2. The withdrawn law is exactly unidentifiable
For every $a>0$, $c>0$ and $0\le p\le2$, the curve $m(u)=a+c|u|^p$ is produced **exactly** by a constant ratio. For $p>2$ it is impossible.

*Proof.* For $0\le p\le2$, $x\mapsto a+cx^{p/2}$ is a Bernstein function, so its reciprocal is completely monotone. Then $\psi(x)=\frac12\int_0^x\frac{ds}{a+cs^{p/2}}$ has a completely monotone derivative, so $\psi$ is a Bernstein function and $H=e^{-\psi}$ is completely monotone. $\psi(x)\to\infty$ exactly when $p\le2$ (logarithmically at $p=2$). For $p>2$, $\psi(\infty)<\infty$, so $H(\infty)>0$. $\blacksquare$

So a fitted floor, slope and exponent, however precise, say nothing about whether the ratio is constant. An exponent above 2 would. The floor $a$ is not evidence of measurement error either.

## Proposition 3. Shape restrictions that can be tested
(i) $m$ never falls as $|u|$ grows: $m'(u)=-u\,\mathrm{Cov}(V,1/V\mid U=u)\ge0$, with equality only if $V$ is constant.

(ii) The *local* slope $\frac{d\ln m}{d\ln u}=u^2\left(E[1/V\mid u]-\frac1{m(u)}\right)$ has no upper bound of 2. Two well-separated ages give a steeper step. The limit 2 applies to laws of the form in Corollary 2 and to long-run growth: $\int^\infty \frac{t}{m(t)}dt$ must diverge.

*Proof.* (i) The posterior density of $V$ is proportional to $v^{-1/2}e^{-u^2/2v}dG(v)$, and the derivative of its logarithm in $u$ is $-u/v$. So $m'=\mathrm{Cov}(V,-u/V\mid u)$, and $V$ and $1/V$ are oppositely ordered. (ii) Expand the covariance: $\mathrm{Cov}(V,1/V)=1-m\,E[1/V\mid u]$. Divergence is the condition $H(\infty)=0$. $\blacksquare$

**Correction to an earlier version.** It said that the apparent exponent "can fall anywhere between 0 and 2". That is right for the fitted law and wrong as a bound on local slopes.

## Theorem 4. A test that does not depend on divergence
Let $T=U^2+\nu s^2/\rho$ and $B=U^2/T$. Under the constant-ratio model, $B\sim\mathrm{Beta}(\frac12,\frac\nu2)$, **and $B$ is independent of $T$, for every $G$**. Given the totals $T_1,\dots,T_N$, the joint law of all $(U^2,s^2)$ does not involve $G$.

*Proof.* Given $V$, $U^2/V\sim\chi^2_1$ and $\nu s^2/(\rho V)\sim\chi^2_\nu$ are independent. Their ratio to the sum, $B$, is $\mathrm{Beta}(\frac12,\frac\nu2)$ and independent of the sum, hence of $T$. The law of $B$ does not involve $V$, so $B$ is independent of $(T,V)$. $\blacksquare$

**Consequence.** Any statistic, including the withdrawn exponent, can be calibrated without divergence times: hold $T$ fixed, redraw $B$, recompute. With $\rho$ known the calibration is exact. With $\rho$ estimated it is approximate, and its level is checked by simulation. Association between $B$ and $T$ means that the ratio changes with the amount of evolution.

**What it assumes.** Normal changes, parts with equal and independent variances, and no measurement error. A noise floor inflates $s^2$ most in young pairs, so it has to be bounded separately.

## Theorem 5. Shared change in more than one dimension
Let the shared change be a vector $\mathbf U\in\mathbb R^d$ with $\mathbf U\mid V\sim N(0,V I_d)$, and $u=|\mathbf U|$. Suppose $E[V^{1-d/2}]<\infty$. Then $m(u)=E[V\mid u]$ must satisfy **the same condition as in Theorem 1**, with the same $H$, for every $d$. For $d\le2$ every such curve is attained. For $d>2$ it is attained if also $\int\lambda^{1-d/2}dQ(\lambda)<\infty$; otherwise only an improper mixing law gives it. In particular, $a+c|u|^p$ with $0\le p<2$ is attained in every dimension, and $p=2$ exactly when $d<2+1/c$.

*Proof.* Let $f_d(u)=\int(2\pi v)^{-d/2}e^{-u^2/2v}dG(v)$ be the density at a point with norm $u$. Since $\int_u^\infty te^{-t^2/2v}dt=ve^{-u^2/2v}$, again $K(u):=\int_u^\infty tf_d(t)\,dt=m(u)f_d(u)$ and $K'=-\frac um K$, so $K(u)=K(0)H(u^2)$. Also
$$K(u)=(2\pi)^{-d/2}\int v^{1-d/2}e^{-u^2/2v}\,dG(v),$$
a mixture of exponentials in $u^2$, so $H$ is completely monotone with $H(\infty)=0$.

Conversely, given $H=\int e^{-x\lambda}dQ$, put $v=1/(2\lambda)$ and $dG\propto v^{d/2-1}dQ\propto\lambda^{1-d/2}dQ$. For $d\le2$ this is finite because $\int\lambda\,dQ<\infty$. For $d>2$ it is finite under the stated condition. Then $K=mf_d$ gives $E[V\mid u]=m(u)$. For $p<2$, $H$ falls faster than any power of $x$, so $Q$ has finite negative moments of every order. For $p=2$, $H(x)=(1+cx/a)^{-1/(2c)}$, so $Q$ is a gamma law with shape $1/(2c)$, and the condition becomes $d<2+1/c$. $\blacksquare$

So the exponent limit of 2 is not special to one-dimensional change. The test extends in the same way: with $T=|\mathbf U|^2+\nu s^2/\rho$, $B=|\mathbf U|^2/T\sim\mathrm{Beta}(\frac d2,\frac\nu2)$, independent of $T$.

## Proposition 6. The curve does not reveal the ratio
Suppose only $y(u)=E[s^2\mid U=u]=\rho\,m(u)$ is observed, and $\rho$ is unknown. Put $\psi(x)=\frac12\int_0^x\frac{ds}{y(\sqrt s)}$, with $y$ continuous and positive.

(i) $y$ is attained with ratio $\rho$ if and only if $e^{-\rho\psi}$ is completely monotone and $\psi(\infty)=\infty$.

(ii) $y$ is attained with **every** $\rho>0$ if and only if $1/y(\sqrt s)$ is completely monotone and $\psi(\infty)=\infty$. This holds exactly when the law of $\lambda=1/(2V)$, tilted as in Theorem 1, is infinitely divisible.

(iii) Every $a+c|u|^p$ with $0\le p\le2$ is attained with every $\rho$, and with $p>2$ with none. The limit of 2 therefore holds without knowing $\rho$.

(iv) The density of $U$ given the curve is $f(u)\propto\frac1{y(u)}\exp\left(-\rho\int_0^u\frac{t\,dt}{y(t)}\right)$. So $\rho$ is identified by the distribution of $U$ once the curve is known. For $p=2$ it is a Student t law with $1+\rho/c$ degrees of freedom.

*Proof.* (i) is Theorem 1 with $m=y/\rho$, for which $H=e^{-\rho\psi}$. (ii) $e^{-\rho\psi}$ is completely monotone for every $\rho>0$ exactly when $\psi$ is a Bernstein function, that is, when $\psi'=\frac1{2y(\sqrt{\cdot})}$ is completely monotone. These are the Laplace transforms of infinitely divisible laws on $[0,\infty)$. (iii) Corollary 2 showed that $1/(a+cs^{p/2})$ is completely monotone for $p\le2$, and that $\psi(\infty)<\infty$ for $p>2$. (iv) is the known density formula with $m=y/\rho$. For $p=2$ the exponential is $(1+cu^2/a)^{-\rho/(2c)}$, so $f\propto(1+cu^2/a)^{-(1+\rho/2c)}$. $\blacksquare$

**The condition in (ii) is strict.** The curve from two equally weighted rates $\lambda=1$ and $5$ has $H=\frac12(e^{-x}+e^{-5x})$. It is attained with $\rho=1$. With $\rho=\frac12$ it is not: $\sqrt H$ is the transform of a law on two points only if that law has an independent square root, and it has none.

## Counterexamples that mark the edges
- **No upper limit on local slope.** Ages 0.01 (90%) and 1 (10%) give a local slope of 4.95. At the point where two ages $v_1\ll v_2$ with weights $g_1,g_2$ are equally likely, the slope is about $\ln\left(\frac{g_1}{g_2}\sqrt{v_2/v_1}\right)$, which grows without limit.
- **A curve that falls anywhere** disproves a constant ratio. So does long-run growth faster than $u^2$.
- **The converse fails.** A ratio that changes with divergence can also produce an attainable curve. Attainability never *proves* a constant ratio.

## Status of each statement
Checks are in `THEOREM_VERIFICATION.md`. Priority is in `NOVELTY_ASSESSMENT.md` (folder 10). Theorem 5 and Proposition 6 were added on 20 December 2026. After reading Cambanis, Fotopoulos & He (2000), we treat the density formula, Proposition 3(i) and the multidimensional formula behind Theorem 5 as known.
