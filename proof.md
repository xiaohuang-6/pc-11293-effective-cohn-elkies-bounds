# Effective All-Dimensional Cohn–Elkies Bounds and Exact Poisson–Mellin-Strip Lower Bounds for the Sphere-Packing Decay Rate

**Problem:** PC-11293 — Exponential decay rate of the unrestricted sphere-packing density.

**Claim:** Partial result. The main open question—whether $a_d = -\log_2(\Delta_d)/d$ converges and the exponential gap $[\alpha_*, 1] = [0.6044005442916777\ldots, 1]$ between $\liminf_{d\to\infty} a_d$ and $\limsup_{d\to\infty} a_d$—remains open.

## 1. Setup and Relation to Prior Work

For each integer $d \ge 1$, let $\Delta_d$ be the supremum of upper densities of packings of congruent balls in $\mathbb{R}^d$ with disjoint interiors, and set $a_d := -\log_2(\Delta_d)/d$. Using the Fourier normalization $\hat f(\xi) = \int_{\mathbb{R}^d} f(x) e^{-2\pi i x\cdot\xi}\,dx$ and unit-ball volume $v_d = \pi^{d/2}/\Gamma(d/2+1)$, the Cohn–Elkies admissible set is
$$\mathcal{A}_d := \{f \in \mathcal{S}(\mathbb{R}^d;\mathbb{R}) : f(0) > 0,\ \hat f \ge 0 \text{ on } \mathbb{R}^d,\ f(x) \le 0 \text{ for } |x| \ge 1\},$$
with linear-programming bound $\mathrm{LP}_d := \frac{v_d}{2^d} \inf_{f \in \mathcal{A}_d} f(0)/\hat f(0) \ge \Delta_d$, optimal radius $r_{\mathrm{CE}}(d) := \inf_{f \in \mathcal{A}_d} (f(0)/\hat f(0))^{1/d}$, and rate $a_d^{\mathrm{LP}} := -\log_2(\mathrm{LP}_d)/d \le a_d$. For $\varsigma \in \{+1,-1\}$, let
$$A_\varsigma(d) := \inf\bigl\{r \ge 0 : \exists\, 0 \neq g \in L^1(\mathbb{R}^d;\mathbb{R}),\ \hat g = \varsigma g,\ g(0)=0,\ g(x) \ge 0 \text{ for } |x| \ge r\bigr\}$$
(evaluated on the continuous Fourier-inversion representative of $g$). For any $F \in \mathcal{A}_d$, rotational averaging preserves admissibility and $F(0)/\hat F(0)$, and taking $a = (F(0)/\hat F(0))^{1/d}$, $h(x) = F(ax)$, $g = \hat h - h$ yields $A_-(d) \le r_{\mathrm{CE}}(d)$. By Proposition A.1 of OpenAI (2026, Ch. 1), $A_+(d) < A_-(d)$ for all $d \ge 1$.

Define the Cohn–Elkies asymptotic exponent and the Kabatiansky–Levenshtein asymptotic exponent:
$$\alpha_* := \frac{1}{2}\log_2\!\left(\frac{2\pi}{e}\right) = 0.60440054429167769534\ldots, \qquad \alpha_{\mathrm{KL}} := 0.59905576686031050060\ldots$$
(the unique maximum of $-\log_2\sin(\theta/2) - \phi_{\mathrm{KL}}(\frac{1-\sin\theta}{2\sin\theta})$ over $\theta \in (\pi/3, \pi/2)$, with $\phi_{\mathrm{KL}}(u) = (1+u)\log_2(1+u) - u\log_2 u$, attained at $\theta^* = 62.997420053844\ldots^\circ$).

**Prior literature (credited in full):**
- **OpenAI (2026, Ch. 1, *Ten Advances in Mathematics and Theoretical Computer Science*):** Proved $\lim_{d\to\infty} \mathrm{LP}_d^{1/d} = \sqrt{e/(2\pi)}$ (hence $\liminf_{d\to\infty} a_d \ge \alpha_*$) and $\lim_{d\to\infty} A_\pm(d)/\sqrt{d} = 1/\pi$, via a Mellin-strip obstruction (§3) and a two-shell Mellin–Fourier construction (§4). Both bounds are ineffective (no explicit dimension thresholds or remainder constants).
- **OpenAI (2026, Ch. 2) and Salmon (2026, arXiv:2610.21263):** Determined the exact asymptotic spherical Delsarte LP rate $F_{\mathrm{S}}(s)$, recovering $\alpha_*$ in the $s \uparrow 1$ limit (asymptotic, ineffective).
- **Lewis (2026, hexagon:2612.00838v1):** Proved an asymptotic five-term expansion of $r_{\mathrm{CE}}(d)^2/2$ and $A_\pm(d)^2/2$ with leading subleading term $A(d/2)^{1/3}$, $A = |a_1|/(\pi^2\sqrt{3})^{2/3}$ ($a_1$ largest Airy zero), and errors $O(d^{-1})$ below and $O(d^{-3/4})$ above, explicitly noting in §7 that giving explicit dimension thresholds and remainder constants for the Airy-sharp constructions—including explicit values of $c_{\min}$ and $C$ in Theorem 5.10—remains open.
- **Campos–Jenssen–Michelen–Sahasrabudhe (arXiv:2312.10026), Klartag (arXiv:2504.05042), Gargava–Gröbner–Simkin (arXiv:2610.12619), and hexagon:2612.02192v3:** Improved lower bounds on $\Delta_d$ (currently $d^{3-o(1)}2^{-d}$ in all sufficiently large $d$), leaving $\limsup_{d\to\infty} a_d \le 1$.
- **Kominers (hexagon:2610.00021v1):** Proved $K_{\mathrm{lat}}(d) \le (\sqrt{2e/\pi}+o(1))^d$.

Here we resolve the effectivity gap on both sides of the Cohn–Elkies problem with completely explicit, self-contained, interval-arithmetic-certified theorems using `flint.arb` (`ctx.dps = 80`).

---

## 2. Main Results

### Theorem 1 (Explicit All-Dimensional Cohn–Elkies Upper Bounds on $\Delta_d$)

For parameters $(a_0, A, B, q, \beta, \delta_U, \gamma)$ satisfying $0 < a_0 < A$, $A + 1 < B$, $0 < \beta < q < \delta_U$, $0 < \gamma < 1$, let $u_0 = 1 + \beta$, $U = 1 + \delta_U$, $Q = e^{-qB}$, and define on $(0,\infty)$:
$$b(a) := (1-\gamma)\,e^{-\delta_U a}\frac{\cosh a}{\cosh(Ua)}, \qquad w_s(a) := -\frac{b(a)e^{-2a}}{2a^2\cosh a}\,\mathbf{1}_{[a_0,A]}(a), \qquad w_B(a) := \frac{Q}{\cosh a}\,\mathbf{1}_{[B,B+1]}(a),$$
$w := w_s + w_B$, $h(\zeta) := \int_0^\infty w(a)(\cos(a\zeta)-1)\,da$, $E_\lambda(t) := \pi^{it/2}\Gamma((\lambda-it)/2)e^{\lambda h(t/\lambda)}$ ($\lambda = d/2$), $P_\pm(\zeta) := \beta + (1 \pm i\zeta)(1 + \zeta^2)$, and
$$f_\pm(r) := \frac{r^{-\lambda}}{2\pi}\int_{\mathbb{R}} E_\lambda(t)P_\pm(t/\lambda)\,r^{it}\,dt \qquad (r > 0).$$
Then for each of the three explicit parameter choices below, $f_\pm$ extend to real radial Schwartz functions on $\mathbb{R}^d$ with $\hat f_- = f_+ > 0$ everywhere, $f_-(0) = f_+(0) > 0$, and $f_-(x) < 0$ for $|x| \ge R_d := e^{v(u_0)}$ (where $v(u) = -\frac{1}{2}\ln\pi + \frac{1}{2}\psi(\lambda(1+u)/2) + \int_0^\infty w(a)a\sinh(ua)\,da$), proving:

1. **($\mathcal{P}_{\mathrm{KL}}$: Explicit beat of the asymptotic Kabatiansky–Levenshtein exponent.)** Taking $(a_0, A, B, \beta, \delta_U, \gamma) = (0.0025, 4.0, 9500, 0.0008, 0.0075, 0.0030)$ and $q = (\beta+\delta_U)/2 = 0.00415$, for every integer $d \ge 2 \times 10^{14}$,
   $$a_d \ge a_d^{\mathrm{LP}} > 0.5997926 > \alpha_{\mathrm{KL}} = 0.5990557668\ldots, \qquad \Delta_d \le \mathrm{LP}_d < 2^{-0.5997926\,d}.$$
2. **($\mathcal{P}_{0.600}$: Explicit crossing of $0.600$.)** Taking $(a_0, A, B, \beta, \delta_U, \gamma) = (0.0020, 4.0, 11500, 0.0007, 0.0060, 0.0025)$ and $q = 0.00335$, for every integer $d \ge 3 \times 10^{14}$,
   $$a_d \ge a_d^{\mathrm{LP}} > 0.6006405 > 0.600, \qquad \Delta_d \le \mathrm{LP}_d < 2^{-0.6006405\,d}.$$
3. **($\mathcal{P}_{\mathrm{rate}}$: Explicit all-dimensional convergence rate.)** Setting $\varepsilon := \lambda^{-1/4} = (d/2)^{-1/4}$ and
   $$a_0 = 1.5\varepsilon,\quad A = \tfrac{1}{8}\ln\lambda + 2,\quad \beta = 0.3\varepsilon,\quad \delta_U = 3\varepsilon,\quad q = 1.65\varepsilon,\quad \gamma = 1.5\varepsilon,\quad B = 0.7\lambda^{1/4}\ln\lambda,$$
   for every integer $d \ge 2 \times 10^{26}$,
   $$\Delta_d \le \mathrm{LP}_d \le \frac{1}{\sqrt{\pi d}}\left(\frac{e}{2\pi}\right)^{d/2}\exp\!\bigl(2.074\,d^{3/4}\bigr), \qquad a_d \ge a_d^{\mathrm{LP}} \ge \alpha_* - 3.0\,d^{-1/4}.$$

*(The certified interval enclosures in `verify.py` give $C_{\mathrm{up}} = [2.07351508860 \pm 1.84\times 10^{-12}] < 2.074$ and $C_{\mathrm{up}}/\ln 2 = [2.99144993553 \pm 4.31\times 10^{-12}] < 3.0$.)*

### Theorem 2 (Exact Closed-Form Poisson–Mellin-Strip Functional and Explicit All-Dimensional Lower Bounds)

1. **(Exact closed forms.)** For $\eta \in (0, 2)$ and $\sigma = 1 - \eta \in (-1, 1)$, let $p_\sigma(u) := \frac{\sin(\pi\eta/2)}{\eta(\cosh(\pi u) + \cos(\pi\eta/2))}$ be the normalized lower-edge harmonic-measure density on the strip $|\operatorname{Im} t| < \lambda$ of OpenAI (2026, Ch. 1, Lemmas 3.2–3.4), and define $I_\sigma(x) := \int_{\mathbb{R}} p_\sigma(u)\ln\sqrt{x^2+u^2}\,du$ ($x \ge 0$), $J_\sigma := -\int_0^1 I_\sigma(x)\,dx$, and $F_\sigma(a) := \int_{\mathbb{R}} p_\sigma(u) f_0(a-u)\,du$ where $f_0(u) := \frac{1}{2}\ln(1+u^2) - 1 + |u|\arctan(1/|u|)$. Then:
   $$\widehat{p_\sigma}(t) = \int_{\mathbb{R}} p_\sigma(u) e^{itu}\,du = \frac{\sinh(\eta t/2)}{(\eta/2)\sinh t} \qquad (t \in \mathbb{R}),$$
   $$I_\sigma(x) = \frac{2}{\eta}\ln\frac{\Gamma\!\bigl(\frac{x+1+\eta/2}{2}\bigr)}{\Gamma\!\bigl(\frac{x+1-\eta/2}{2}\bigr)} + \ln 2 \qquad (x \ge 0),$$
   $$J_\sigma = \ln\frac{\pi}{2} + \sum_{k=1}^\infty \frac{2^{2k}-2}{k(2k+1)\,4^{2k}}\,\zeta(2k)\,\eta^{2k} = \ln\frac{\pi}{2} + \frac{\pi^2}{144}\eta^2 + \frac{7\pi^4}{115200}\eta^4 + \cdots,$$
   $$E_\sigma(0) := \frac{1}{2}\bigl(I_\sigma(1) - I_\sigma(0)\bigr) = \frac{1}{\eta}\ln\frac{\Gamma(1+\eta/4)\,\Gamma\!\bigl(\frac{1-\eta/2}{2}\bigr)}{\Gamma(1-\eta/4)\,\Gamma\!\bigl(\frac{1+\eta/2}{2}\bigr)} \xrightarrow{\eta\downarrow 0} \ln 2,$$
   and uniformly for all $a \in \mathbb{R}$ and all $\eta \in (0, 2)$,
   $$F_\sigma(a) - F_\sigma(0) = \int_0^\infty (1 - \cos(at))\,\frac{\sinh(\eta t/2)}{(\eta/2)\sinh t}\,\frac{1 - e^{-t}}{t^2}\,dt \ge \ln\!\left(\frac{\pi|a|/2}{\tanh(\pi|a|/2)}\right).$$

2. **(Universal positive-definite Binet decomposition.)** For every real $\lambda > 0$, every $c > 0$, and every $u \in \mathbb{R}\setminus\{0\}$, the lower-boundary majorant $h_\lambda(y) := \lambda\ln(2\pi\lambda c^2) + \ln|\Gamma(-iy/2)| - \ln|\Gamma(\lambda+iy/2)|$ satisfies
   $$h_\lambda(2\lambda u) = \lambda\bigl[\ln(2\pi c^2) - f_0(u)\bigr] + \frac{1}{2}\ln\frac{\sqrt{1+u^2}}{|u|} - \frac{1}{2}\ln\!\bigl(1 - e^{-2\pi\lambda|u|}\bigr) - B_\lambda(2\lambda u),$$
   where $B_\lambda(y) := \int_0^\infty \bigl(\frac{1}{2}-\frac{1}{t}+\frac{1}{e^t-1}\bigr)\frac{e^{-\lambda t}}{t}\cos(yt/2)\,dt > 0$ strictly for all $\lambda > 0$ and all $y \in \mathbb{R}$.

3. **(Explicit all-dimensional lower bounds with positive $d^{-2/3}$ shift.)** Maximizing the asymptotic strip exponent $g(A) := -\frac{\pi^2}{288}A^2 + \frac{3\ln A + \ln(\pi^3/96)}{2A}$ yields the unique maximizer $A_* = [2.28952018333777858 \pm 3.48\times 10^{-18}]$, $g(A_*) = [0.116247590232998700 \pm 5.72\times 10^{-20}]$, and optimal strip coefficient $c_0^{\mathrm{opt}} = \frac{2^{2/3}}{\pi}g(A_*) = [0.05873821573072890 \pm 4.43\times 10^{-18}]$. Using $\eta(d)$ certified in `verify.py`:
   - **(Strict threshold for all $d \ge 110$):** For every integer $d \ge 110$,
     $$r_{\mathrm{CE}}(d) \ge A_-(d) > A_+(d) > \frac{\sqrt{d}}{\pi}.$$
   - **(Explicit $d^{-2/3}$ shift for $d \ge 50{,}000$):** For every integer $d \ge 50{,}000$,
     $$r_{\mathrm{CE}}(d) \ge A_-(d) > A_+(d) \ge \frac{\sqrt{d}}{\pi} + 0.050\,d^{-1/6},$$
     $$\mathrm{LP}_d \ge \frac{1}{\sqrt{\pi d}}\left(\frac{e}{2\pi}\right)^{d/2}\exp\!\bigl(0.157\,d^{1/3}\bigr), \qquad a_d^{\mathrm{LP}} \le \alpha_* - 0.226\,d^{-2/3} + \frac{\log_2(\pi d)}{2d}.$$
   - **(Explicit $d^{-2/3}$ shift for $d \ge 1{,}000{,}000$):** For every integer $d \ge 1{,}000{,}000$,
     $$r_{\mathrm{CE}}(d) \ge A_-(d) > A_+(d) \ge \frac{\sqrt{d}}{\pi} + 0.055\,d^{-1/6},$$
     $$\mathrm{LP}_d \ge \frac{1}{\sqrt{\pi d}}\left(\frac{e}{2\pi}\right)^{d/2}\exp\!\bigl(0.1727\,d^{1/3}\bigr), \qquad a_d^{\mathrm{LP}} \le \alpha_* - 0.249\,d^{-2/3} + \frac{\log_2(\pi d)}{2d}.$$

*(Note: Theorem 2(3) does not supersede Lewis's sharp Airy coefficient $\pi A 2^{-1/3} = |a_1|(6\pi)^{-1/3} \approx 0.8779$; rather, it supplies an elementary, completely explicit, effective lower bound of the exact $d^{-2/3}$ order—and strict positivity $r_{\mathrm{CE}}(d) > \sqrt{d}/\pi$ from $d = 110$ onward—without Airy asymptotics, de Branges spaces, or compactness.)*

---

## 3. Complete Proof of Theorem 1

### 3.1 Preliminaries, Fourier symmetry, and exact damping ratio

Set $\lambda = d/2$ and recall the radial Mellin–Hankel representation (OpenAI 2026, Ch. 1, §2.2): for $f \in \mathcal{S}_{\mathrm{rad}}(\mathbb{R}^d;\mathbb{R})$ with $X_f(t) = \int_0^\infty f(r)r^{\lambda-it-1}\,dr$, we have $f(r) = \frac{r^{-\lambda}}{2\pi}\int_{\mathbb{R}} X_f(t)r^{it}\,dt$ and $X_{\hat f}(t) = m_\lambda(t) X_f(-t)$ with $m_\lambda(t) = \pi^{it}\Gamma((\lambda-it)/2)/\Gamma((\lambda+it)/2)$.

Since $w$ is compactly supported and bounded, $h(\zeta)$ is even and entire, bounded on every horizontal strip. By standard Stirling bounds on $\Gamma((\lambda-it)/2)$, for every fixed horizontal line $t = s + i\tau$ away from the poles $t = -i(\lambda+2n)$ ($n \in \mathbb{Z}_{\ge 0}$), $|X_{f_\pm}(s+i\tau)| \le C_{d,\tau}(1+|s|)^{(\lambda+\tau-1)/2+3} e^{-\pi|s|/4}$. Shifting contours upward arbitrarily far gives rapid decay of $f_\pm$ and all derivatives as $r\to\infty$; shifting downward past the poles $t = -i(\lambda+2n)$ yields a convergent/asymptotic even-power expansion in $r^{2n}$. Conjugate symmetry $\overline{X_{f_\pm}(t)} = X_{f_\pm}(-t)$ makes $f_\pm$ real-valued. Since $h$ is even, $m_\lambda(t)E_\lambda(-t) = E_\lambda(t)$, and since $P_-(-\zeta) = P_+(\zeta)$, we obtain $\hat f_- = f_+$. The first pole $t = -i\lambda$ contributes (with $\operatorname{Res}_{z=0}\Gamma(z) = 1$, $\frac{\lambda-it}{2} = -\frac{i}{2}(t+i\lambda)$, so $\operatorname{Res}_{t=-i\lambda}\Gamma((\lambda-it)/2) = 2i$, and clockwise/downward shift sign $-i$):
$$f_\pm(0) = 2\pi^{\lambda/2} e^{\lambda h(-i)} P_\pm(-i) = 2\pi^{\lambda/2} e^{\lambda h(i)} \beta > 0.$$
Thus $f_\pm \in \mathcal{S}_{\mathrm{rad}}(\mathbb{R}^d;\mathbb{R})$, $\hat f_- = f_+$, and $f_-(0) = f_+(0) > 0$.

Define $\mu_{\lambda,\eta}(a) := \frac{e^{-\eta a}}{a(1-e^{-2a/\lambda})}$ ($\eta > 0$, $a > 0$). Note that $\frac{1-e^{-x}}{x} \in [\frac{1}{1+x}, 1]$ for all $x > 0$ (since $e^x \ge 1+x$ and $1-e^{-x} \le x$), hence
$$\frac{\lambda e^{-\eta a}}{2a^2} \le \mu_{\lambda,\eta}(a) \le \frac{\lambda e^{-\eta a}}{2a^2}\left(1 + \frac{2a}{\lambda}\right) \qquad (a > 0,\ \eta > 0,\ \lambda > 0). \tag{1}$$

**Lemma 1.1 (Exact uniform damping ratio).** *For every $\lambda > 0$, every $u \in (-1, U]$, and every $a \in [a_0, A]$,*
$$\frac{\lambda|w_s(a)|\cosh(ua)}{\mu_{\lambda,1+u}(a)} \le 1 - \gamma.$$

*Proof.* Direct substitution gives $\frac{\lambda|w_s(a)|\cosh(ua)}{\mu_{\lambda,1+u}(a)} = b(a)\frac{1-e^{-2a/\lambda}}{2a/\lambda} e^{(u-1)a}\frac{\cosh(ua)}{\cosh a}$. Since $\frac{1-e^{-x}}{x} \le 1$ and $\frac{\partial}{\partial u}(e^{(u-1)a}\cosh(ua)) = a e^{(2u-1)a} > 0$ for $a > 0$, the product over $u \le U$ is maximized at $u = U$, where $b(a) e^{\delta_U a}\frac{\cosh(Ua)}{\cosh a} = 1 - \gamma$. $\square$

### 3.2 Saddle geometry, exact phase decomposition, and log-radius bound

For $u > -1$, set $\eta = 1 + u > 0$, $m = \lambda\eta/2 > 0$, and
$$v(u) := -\frac{1}{2}\ln\pi + \frac{1}{2}\psi(m) + \int_0^\infty w(a)a\sinh(ua)\,da, \qquad V(u) := v'(u) = \frac{\lambda}{4}\psi'(m) + \int_0^\infty w(a)a^2\cosh(ua)\,da.$$
Write $V(u) = V_0(u) + V_B(u)$ with $V_0(u) = V_\gamma(u) - V_s(u)$, where $V_\gamma(u) = \frac{\lambda}{4}\psi'(m) = \frac{1}{\lambda}\int_0^\infty a^2\mu_{\lambda,\eta}(a)\,da$, $V_s(u) = \int_{a_0}^A |w_s(a)|a^2\cosh(ua)\,da$, and $V_B(u) = \int_B^{B+1} w_B(a)a^2\cosh(ua)\,da$.

Using Binet's integral $\ln\Gamma(m - i\lambda T/2) - \ln\Gamma(m) + \frac{i\lambda T}{2}\psi(m) = \int_0^\infty (e^{iaT} - 1 - iaT)\mu_{\lambda,\eta}(a)\,da$, shifting the Mellin contour to $t = \lambda(T + iu)$ at $r = e^{v(u)}$ yields
$$f_\pm(e^{v(u)}) = \frac{\lambda E_\lambda(i\lambda u) e^{-(1+u)\lambda v(u)}}{2\pi}\, I_{\lambda,P_\pm}(u), \qquad I_{\lambda,P_\pm}(u) := \int_{\mathbb{R}} e^{L_u(T)} P_\pm(T+iu)\,dT,$$
where $L_u(T) = -D_u(T) - i\Phi_u(T)$ with $D_u = D_\gamma - D_s + D_B = D_0 + D_B$, $\Phi_u = \Phi_0 - \Phi_B$, and:
$$D_u(T) = \lambda\int_0^\infty \left(\frac{\mu_{\lambda,\eta}(a)}{\lambda} + w(a)\cosh(ua)\right)(1 - \cos(aT))\,da,$$
$$\Phi_u(T) = \lambda\int_0^\infty \left(\frac{\mu_{\lambda,\eta}(a)}{\lambda} - w(a)\sinh(ua)\right)(aT - \sin(aT))\,da.$$
Since $D_u$ is even and $\Phi_u$ is odd, writing $P_\pm(T+iu) = (P_\pm(iu) + c_2^\pm(u)T^2) + i(c_1^\pm(u)T + c_3^\pm T^3)$ gives
$$I_{\lambda,P_\pm}(u) = 2\int_0^\infty e^{-D_u(T)}\Bigl[\bigl(P_\pm(iu) + c_2^\pm(u)T^2\bigr)\cos\Phi_u(T) + \bigl(c_1^\pm(u)T + c_3^\pm T^3\bigr)\sin\Phi_u(T)\Bigr]\,dT, \tag{2}$$
where direct expansion of $P_\pm(\zeta) = \beta + (1\pm i\zeta)(1+\zeta^2)$ yields:
- $P_+(iu) = \beta + (1-u)^2(1+u) > 0$ ($u > -1$), $c_1^+(u) = (1-u)(3u+1)$, $c_2^+(u) = 1-3u$, $c_3^+ = +1$;
- $P_-(iu) = \beta + (1-u)(1+u)^2 \le -\beta((2+\beta)^2 - 1) < -3\beta < 0$ ($u \ge u_0 = 1+\beta$, since $\frac{d}{du}P_-(iu) = (1+u)(1-3u) < 0$ for $u > 1/3$), $c_1^-(u) = (3u-1)(u+1) > 0$ ($u > 1/3$), $c_2^-(u) = 3u+1$, $c_3^- = -1$.

Define $\phi(x) := x\arctan x - \frac{1}{2}\ln(1+x^2)$ for $x \ge 0$. Differentiating twice gives $\phi'(x) = \arctan x$, $\phi''(x) = \frac{1}{1+x^2} = \int_0^\infty e^{-a}\cos(ax)\,da$, so $\int_0^\infty \frac{e^{-\eta a}}{a^2}(1-\cos(aT))\,da = \eta\phi(|T|/\eta)$. By (1),
$$D_\gamma(T) \ge \frac{\lambda\eta}{2}\,\phi(|T|/\eta) \qquad (\forall\,\lambda>0,\ \eta>0,\ T\in\mathbb{R}). \tag{3}$$
Note three elementary properties of $\phi$:
- $\phi(x) \ge \frac{x^2}{2} - \frac{x^4}{12}$ for all $x \ge 0$ (since $\arctan t \ge t - t^3/3$);
- $\phi(x)/x^2$ is strictly decreasing on $(0,\infty)$ (derivative $(\ln(1+x^2) - x\arctan x)/x^3 < 0$, since $(\ln(1+x^2)-x\arctan x)' = \frac{x}{1+x^2} - \arctan x < 0$), hence $\phi(x) \ge \phi(1)x^2$ on $[0,1]$ and $\phi(x) \ge 4\phi(1/2)x^2$ on $[0,1/2]$;
- $\phi(x) \ge \phi(1)x$ for all $x \ge 1$ (since $\phi'(x) = \arctan x \ge \pi/4 > \phi(1) = \pi/4 - \frac{1}{2}\ln 2$).

We also use the exact polygamma inequalities (for all $m > 0$, from $\psi(m) = \ln m - \frac{1}{2m} - \int_0^\infty (\frac{1}{2}-\frac{1}{t}+\frac{1}{e^t-1})e^{-mt}\,dt$ and $\frac{1}{2}-\frac{1}{t}+\frac{1}{e^t-1} \in (0, \frac{t}{12})$):
$$\psi(m) < \ln m - \frac{1}{2m}, \qquad \frac{1}{m} < \psi'(m) < \frac{1}{m} + \frac{1}{2m^2} + \frac{1}{6m^3}, \qquad 0 < -\psi''(m) < \frac{1}{m^2} + \frac{1}{m^3} + \frac{1}{2m^4}. \tag{4}$$
*(Proof: for all $t > 0$, $\frac{t}{1-e^{-t}} \in (1,\, 1+\frac{t}{2}+\frac{t^2}{12}]$, since multiplying by $e^{t/2}(1-e^{-t})/t$ gives $2(1 + \frac{t^2}{12})\sinh(t/2) - t\cosh(t/2) = \sum_{k=0}^\infty \frac{2(t/2)^{2k+1}}{(2k+1)!}\cdot\frac{4k(k-1)}{3} > 0$. Integrating this bound against $e^{-mt}\,dt$ and $t e^{-mt}\,dt$ gives the bounds on $\psi'(m) = \int_0^\infty \frac{te^{-mt}}{1-e^{-t}}\,dt$ and $-\psi''(m) = \int_0^\infty \frac{t^2 e^{-mt}}{1-e^{-t}}\,dt$.)*

**Lemma 1.2 (Log-radius upper bound).** *Recall the exact identity $\int_0^\infty \frac{e^{-2a}}{2a}\tanh a\,da = \frac{1}{2}\ln\frac{\pi}{2}$ (OpenAI 2026, Ch. 1, (32); proved via $\int_0^\infty \frac{e^{-2a}}{2a}(1-e^{-2a})(1+e^{-2a})^{-1}\,da$ and Frullani/duplication) and $\int_0^\infty e^{-2a}\tanh a\,da = \ln 2 - \frac{1}{2}$ (substitute $x = e^{-2a}$: $\int_0^1 (\frac{1}{1+x}-\frac{1}{2})\,dx = \ln 2 - \frac{1}{2}$). Then for all $\lambda > 0$,*
$$v(u_0) - \ln\frac{\sqrt{d}}{\pi} < \frac{1}{2}\ln\!\left(1 + \frac{\beta}{2}\right) + \frac{1}{2}\ln\frac{\pi}{2} - \int_{a_0}^A |w_s(a)|a\sinh(u_0 a)\,da + (B+1)Qe^{\beta(B+1)}. \tag{5}$$
*Proof.* Substitute $m = \lambda(2+\beta)/2$, $\sqrt{d} = \sqrt{2\lambda}$, and $\psi(m) < \ln m$ from (4) into the definition of $v(u_0)$, and use $\sinh(u_0 a)/\cosh a \le e^{(u_0-1)a} = e^{\beta a}$ on $[B, B+1]$. $\square$

For the parametric family $\mathcal{P}_{\mathrm{rate}}$, bounding $\frac{1}{2}\ln(1+\beta/2) \le \beta/4$, $\int_0^{a_0} \frac{e^{-2a}\tanh a}{2a}\,da \le a_0/2$, $\int_A^\infty \frac{e^{-2a}\tanh a}{2a}\,da \le \frac{e^{-2A}}{4A}$, and on $[a_0, A]$ using $\sinh(u_0 a)/\sinh a \ge 1$ and $b(a) \ge (1-\gamma)e^{-2\delta_U a} \ge 1 - \gamma - 2\delta_U a$ (since $\cosh(Ua)/\cosh a \le e^{\delta_U a}$) gives
$$v(u_0) - \ln\frac{\sqrt{d}}{\pi} \le \left(\frac{c_\beta}{4} + \frac{c_a}{2} + \frac{e^{-2c_A}}{4A_0} + \frac{c_\gamma}{2}\ln\frac{\pi}{2} + c_U\!\left(\ln 2 - \tfrac{1}{2}\right) + \frac{(B_0+1)Q_0 e^{\beta_0(B_0+1)}}{\varepsilon_0}\right)\varepsilon =: C_R \varepsilon$$
for all $\lambda \ge \lambda_0$. (For $\mathcal{P}_{\mathrm{KL}}$ and $\mathcal{P}_{0.600}$, `verify.py` encloses the integral in (5) directly via exact monotone factorization on a geometric partition of $[a_0, A]$: $b(a)$ and $e^{-2a}\tanh a/(2a)$ are strictly decreasing, while $\sinh(u_0 a)/\sinh a$ is strictly increasing.)

### 3.3 Exact upper bound on $D_u(T)$ and positivity/negativity across all three regimes

By Lemma 1.1 and $w_B \ge 0$, for every $u \in (-1, U]$ and $a > 0$ the integrand weight $\frac{\mu_{\lambda,\eta}(a)}{\lambda} + w(a)\cosh(ua)$ is nonnegative. Using $1 - \cos x \le x^2/2$ yields the exact global upper bound
$$D_u(T) \le \frac{\lambda V(u)}{2}\,T^2 \qquad (\forall\, u \in (-1, U],\ \forall\, T \in \mathbb{R}). \tag{6}$$
*(For $u \in [U, \infty)$, where Lemma 1.1 does not apply, Regime 2 replaces (6) with the variance-dominance bound (6') below.)*
For $V_B(u)$ and $M_{3,B}(u) = \int_B^{B+1} w_B(a)a^3\cosh(ua)\,da$, we have $M_{3,B}(u) \le (B+1)V_B(u)$, $M_{4,B}(u) \le (B+1)^2 V_B(u)$, and for $u \in [1, U]$ (writing $\delta = u - 1 \ge 0$),
$$0.99\,B^2 Q e^{\delta B} \le V_B(u) \le (B+1)^2 Q e^{\delta(B+1)} \qquad (\text{since } B > 10 \implies (1+e^{-2B})^{-1} > 0.99). \tag{7}$$
Moreover, for any $V_0 > 0$ and any $x \ge 0$, elementary calculus gives the exact uniform maxima
$$\sup_{x \ge 0}\frac{x}{(V_0+x)^{3/2}} = \frac{2}{3\sqrt{3}\,\sqrt{V_0}}, \qquad \sup_{x \ge 0}\frac{x}{(V_0+x)^2} = \frac{1}{4V_0}. \tag{8}$$
Identity (8) eliminates every transition gap between $u = u_0$ and $u = U$ regardless of the magnitude of $V_B(u) \in [0,\infty)$.

**Lemma 1.3 (Resonance floor for $w_B$).** *For all $T \in \mathbb{R}$, $B > 10$, and $u \ge 1$ (with $\delta = u-1$),*
$$D_B(T) \ge \frac{1}{27}\,\lambda Q e^{\delta B}\min(T^2, 1),$$
*and for all $u \in \mathbb{R}$ and $|T| \le T_0 := \frac{1}{2(B+1)}$,*
$$D_B(T) \ge \frac{47}{96}\,\lambda V_B(u)\,T^2.$$
*Proof.* $\int_B^{B+1}(1-\cos(aT))\,da = 1 - \operatorname{sinc}(T/2)\cos((B+1/2)T) \ge 1 - |\operatorname{sinc}(T/2)|$. For $|x| \le 1$, $\operatorname{sinc}(x) \le 1 - x^2/6 + x^4/120 \le 1 - 19x^2/120$, so $1 - |\operatorname{sinc}(T/2)| \ge \frac{19}{480}T^2 > \frac{1}{26}T^2$ for $|T| \le 2$; for $|x| > 1$, $|\operatorname{sinc}(x)| \le \sin 1 < 0.842$, so $1 - |\operatorname{sinc}(T/2)| > \frac{1}{7} > \frac{1}{26}$. Multiplying by $\frac{\cosh(ua)}{\cosh a} \ge (1+e^{-2B})^{-1} e^{\delta B} > \frac{26}{27}e^{\delta B}$ gives the first bound. For $|T| \le T_0$ and any $u \in \mathbb{R}$, $|aT| \le 1/2$ on $[B, B+1]$, so $1 - \cos(aT) \ge \frac{a^2 T^2}{2}(1 - \frac{1}{48}) = \frac{47}{96}a^2 T^2$, and $w_B(a)\cosh(ua) \ge 0$ gives the second bound. $\square$

We now verify the signs of (2) across all four regimes (every numerical inequality is certified in `verify.py`). Write $G_m(c) := \int_0^\infty \tau^m e^{-c\tau^2}\,d\tau = \frac{\Gamma((m+1)/2)}{2c^{(m+1)/2}}$ ($c > 0$, $m \ge 0$); in particular $G_2(c) = \frac{\sqrt{\pi}}{4c^{3/2}}$, $G_4(c) = \frac{3\sqrt{\pi}}{8c^{5/2}}$, and $G_6(c) = \frac{15\sqrt{\pi}}{16c^{7/2}}$.

**Regime 1a ($u \in [u_*, 1/2]$, $\eta \in [2m_*/\lambda, 3/2]$, $P = P_+$, with $m_* \ge 800$).**
Let $V_{s,\mathrm{1a}} := \int_0^\infty \frac{e^{-2a}\cosh(a/2)}{2\cosh a}\,da$. Note that $\frac{\cosh(a/2)}{2\cosh a} = \frac{e^{-a/2}}{2}\frac{1+e^{-a}}{1+e^{-2a}} < e^{-a/2}$ for all $a > 0$, so the tail on $[12,\infty)$ satisfies $\int_{12}^\infty \frac{e^{-2a}\cosh(a/2)}{2\cosh a}\,da < \int_{12}^\infty e^{-5a/2}\,da = \frac{2}{5}e^{-30}$ (used in `verify.py`). Then $\eta V_s(u) \le 1.5\,V_{s,\mathrm{1a}}$ uniformly for all $u \in [-1, 1/2]$: on $[-1, 0]$, $\eta \le 1$ and $\cosh(ua) \le \cosh a$ give $\eta V_s(u) \le \int_0^\infty \frac{e^{-2a}}{2}\,da = \frac{1}{4} < 1.5\,V_{s,\mathrm{1a}}$ (certified in `verify.py`), while on $[0, 1/2]$, $\eta \le 1.5$ and $\cosh(ua) \le \cosh(a/2)$ give $\eta V_s(u) \le 1.5\,V_{s,\mathrm{1a}}$. Hence $V(u) \ge V_0(u) \ge \frac{1}{2\eta} - \frac{1.5\,V_{s,\mathrm{1a}}}{\eta} = c_{V,\mathrm{1a}}/\eta$ with $c_{V,\mathrm{1a}} = (1-3V_{s,\mathrm{1a}})/2 > 0.16$. Setting $\tau = \sqrt{\lambda V(u)}\,T$ and $T_* = K_{1a}/\sqrt{\lambda V(u)}$ ($K_{1a} = 5.0$), we have $x_* := K_{1a}/\sqrt{2m_* c_{V,\mathrm{1a}}} \le 0.5$ (so $T/\eta \le x_*$ on $[0, T_*]$), $T_* \le K_{1a}\sqrt{1.5/(\lambda c_{V,\mathrm{1a}})} \le T_0 = \frac{1}{2(B+1)}$ (certified in `verify.py`), and $T \le \eta\tau/\sqrt{2m_* c_{V,\mathrm{1a}}} \le 1.5\,\tau/\sqrt{2m_* c_{V,\mathrm{1a}}}$.

To bound the central integral rigorously from below, we use a **two-sided** Gaussian enclosure on $D_u(T)$ for $T \in [0, T_*]$:
- *Upper bound:* By (6) (valid since $u \le 1/2 < U$), $D_u(T) \le \tau^2/2$, so $e^{-D_u(T)} \ge e^{-\tau^2/2}$.
- *Lower bound:* Using (3), $\phi(x) \ge \frac{x^2}{2} - \frac{x^4}{12}$, $V_\gamma(u) < \frac{1}{2\eta}(1 + \frac{1}{2m} + \frac{1}{6m^2})$ from (4), and $D_s(T) \le \frac{\lambda V_s(u)}{2}T^2$ (since $1 - \cos x \le x^2/2$), we obtain
  $$D_0(T) \ge \frac{\lambda V_0(u)}{2}T^2 - \frac{\lambda T^2}{2\eta}\left(\frac{x_*^2}{12} + \frac{1}{4m_*} + \frac{1}{12m_*^2}\right) \ge \frac{1}{2}\left(1 - \frac{\frac{x_*^2}{12} + \frac{1}{4m_*} + \frac{1}{12m_*^2}}{c_{V,\mathrm{1a}}}\right)\lambda V_0(u)T^2.$$
  Combining with Lemma 1.3 ($D_B(T) \ge \frac{47}{96}\lambda V_B(u)T^2$ on $[0, T_*] \subseteq [0, T_0]$) gives $D_u(T) \ge c_{q,\mathrm{1a}}\tau^2$ uniformly on $[0, K_{1a}]$ and for all $V_B \ge 0$, where $c_{q,\mathrm{1a}} := \min\bigl\{\frac{1}{2}(1 - (\frac{x_*^2}{12} + \frac{1}{4m_*} + \frac{1}{12m_*^2})/c_{V,\mathrm{1a}}),\, \frac{47}{96}\bigr\} > 0.474 > 0.47$ (certified in `verify.py`).

On $u \in [u_*, 1/2]$: $P_+(iu) \ge \eta/4$, $|c_1^+(u)| \le 4$, $|c_2^+(u)| \le 4$, and $|\Phi_u(T)| \le \phi_{c,\mathrm{1a}}\tau^3$ (using (4) for $-\psi''(m)$, $M_{3,s} \le \int_0^\infty \frac{a e^{-2a}}{2}\,da = 1/8$ since $|\sinh(ua)| \le \sinh a$, and $M_{3,B}(1) < 10^{-4}$). Using $(P_+ + c_2^+ T^2)\cos\Phi_u \ge P_+(1 - \Phi_u^2/2) - |c_2^+|T^2$ and $|\sin\Phi_u| \le |\Phi_u|$ (both independent of the sign of $\Phi_u$), writing $E_{\mathrm{1a}}(\tau) := \frac{1}{2}\phi_{c,\mathrm{1a}}^2\tau^6 + \frac{12}{m_* c_{V,\mathrm{1a}}}\tau^2 + \frac{16\phi_{c,\mathrm{1a}}}{\sqrt{2m_* c_{V,\mathrm{1a}}}}\tau^4 + \frac{9\phi_{c,\mathrm{1a}}}{(2m_* c_{V,\mathrm{1a}})^{3/2}}\tau^6 \ge 0$, and applying $e^{-D_u(T)}(1 - E_{\mathrm{1a}}(\tau)) \ge e^{-\tau^2/2} - E_{\mathrm{1a}}(\tau)e^{-c_{q,\mathrm{1a}}\tau^2}$ gives the central lower bound on $[0, K_{1a}]$:
$$\sqrt{\frac{\pi}{2}} - \frac{e^{-K_{1a}^2/2}}{K_{1a}} - \left[\frac{\phi_{c,\mathrm{1a}}^2}{2}\,G_6(c_{q,\mathrm{1a}}) + \frac{12}{m_* c_{V,\mathrm{1a}}}\,G_2(c_{q,\mathrm{1a}}) + \frac{16\phi_{c,\mathrm{1a}}}{\sqrt{2m_* c_{V,\mathrm{1a}}}}\,G_4(c_{q,\mathrm{1a}}) + \frac{9\phi_{c,\mathrm{1a}}}{(2m_* c_{V,\mathrm{1a}})^{3/2}}\,G_6(c_{q,\mathrm{1a}})\right].$$
For the tail $T \ge T_*$, using $|P_+(T+iu)|/P_+(iu) \le 1 + 16(T/\eta) + 16\eta(T/\eta)^2 + 4\eta^2(T/\eta)^3$, split into four intervals:
- $[T_*, \min(0.5\eta, 1)]$: by (3), $\phi(x) \ge 4\phi(1/2)x^2$, and $\eta V_s(u) \le 1.5\,V_{s,\mathrm{1a}}$, $D_u(T) \ge c_{\mathrm{tail,1a}}\tau^2$ with $c_{\mathrm{tail,1a}} = (4\phi(1/2) - 1.5\,V_{s,\mathrm{1a}})/(2 c_{V,\mathrm{1a}}^{\mathrm{hi}}) > 0.14$;
- $[0.5\eta, \min(\eta, 1)]$: $D_u(T) \ge \frac{m}{4}(\phi(1) - 1.5\,V_{s,\mathrm{1a}})$ and the polynomial factor is $\le 1 + 16 + 16(1.5) + 4(2.25) = 50$;
- $[\eta, 1]$ (occurring only when $\eta < 1$, so $T/\eta \ge 1$ and the polynomial factor is $\le 37(T/\eta)^3$): since $D_s(T) \le \lambda\phi(T/2) \le \frac{\lambda T^2}{8} \le \frac{\lambda T^2}{4}$, (3) gives $D_u(T) \ge \frac{\lambda}{2}(\phi(1) - 0.25)T$;
- $[1, \infty)$ (where $r = T/\eta \ge 2/3$ since $\eta \le 1.5$, so the polynomial factor is $\le ((3/2)^3 + 16(3/2)^2 + 24(3/2) + 9)r^3 = \frac{675}{8}(T/\eta)^3 = 84.375(T/\eta)^3$): since $\phi(x)/x \ge \frac{2}{3}\phi(1)$ for all $x \ge 2/3$ (using $\phi(x)/x^2 \ge \phi(1)$ on $[2/3, 1]$ and $\phi(x)/x \ge \phi(1)$ on $[1, \infty)$), Lemma 1.1 and (3) give $D_u(T) \ge \gamma D_\gamma(T) \ge \frac{\phi(1)}{3}\gamma\lambda T$.

In all three parameter sets, `verify.py` certifies $\text{main}_{\mathrm{1a}} > 0.8838 > 0.1760 > \text{tail}_{\mathrm{1a}}$, proving $I_{\lambda,P_+}(u) > 0$ for all $u \in [u_*, 1/2]$.

**Regime 1b ($u \in [1/2, U]$ for $P_+$ and $u \in [u_0, U]$ for $P_-$, arbitrary $V_B(u) \ge 0$).**
By (1) and (4), for all $u \in [1/2, U]$ ($\eta \in [3/2, 2+\delta_U]$, $\delta_U \le 0.01$),
$$V_0(u) \ge \frac{1}{2\eta}\left[\gamma + (1-\gamma)(1 - e^{-\eta a_0})\right] \ge \frac{\gamma + (1-\gamma)a_0/(1+3a_0)}{2(2+\delta_U)} =: V_{0,\mathrm{lo}}$$
(using $1 - e^{-x} \ge x/(1+x)$). We certify $T_* := K_{1b}/\sqrt{\lambda V(u)} \le K_{1b}/\sqrt{\lambda V_{0,\mathrm{lo}}} \le T_0 = \frac{1}{2(B+1)}$ ($K_{1b} = 4.5$). On $|T| \le T_0$:
- $1 - \cos x \ge \frac{x^2}{2} - \frac{x^4}{24}$ and the corrected upper bound (1) yield
  $$M_{4,0}(u) \le \int_0^\infty \frac{\mu_{\lambda,\eta}(a)}{\lambda}\,a^4\,da \le \frac{1}{2}\int_0^\infty \left(1 + \frac{2a}{\lambda}\right)a^2 e^{-\eta a}\,da = \frac{1}{\eta^3} + \frac{6}{\lambda\eta^4} \le \frac{8}{27} + \frac{32}{27\lambda_0} < 0.30$$
  (for $\eta \ge 3/2$, $\lambda \ge \lambda_0$), giving $D_0(T) \ge \frac{\lambda V_0(u)}{2}(1 - \frac{M_{4,0}^{\mathrm{ub}} T_0^2}{12 V_{0,\mathrm{lo}}})T^2 \ge 0.48\lambda V_0(u)T^2$.
- Combined with Lemma 1.3 ($\frac{47}{96} > 0.48$), $D_u(T) \ge c_{q,\mathrm{1b}}\lambda V(u)T^2 = c_{q,\mathrm{1b}}\tau^2$ ($c_{q,\mathrm{1b}} = 0.48$) uniformly over all $V_B(u) \ge 0$, while (6) gives $D_u(T) \le \tau^2/2$ since $u \le U$.
- Write $\Phi_u(T) = \Phi_0(T) - \Phi_B(T)$, where $\Phi_0(T) = \lambda\int_0^\infty (\mu_{\lambda,\eta}(a)/\lambda + |w_s(a)|\sinh(ua))(aT - \sin(aT))\,da > 0$ and $\Phi_B(T) = \lambda\int_B^{B+1} w_B(a)\sinh(ua)(aT - \sin(aT))\,da \ge 0$. For all $u \in [0, U]$, Lemma 1.1 implies $|w_s(a)|\sinh(ua) \le |w_s(a)|\cosh(ua) \le (1-\gamma)\mu_{\lambda,\eta}(a)/\lambda$, so by the corrected upper bound (1), $\mu_{\lambda,\eta}(a)/\lambda + |w_s(a)|\sinh(ua) \le 2\mu_{\lambda,\eta}(a)/\lambda \le \frac{e^{-\eta a}}{a^2}(1 + \frac{2a}{\lambda})$, and hence
  $$M_{3,0}^{\mathrm{true}}(u) := \int_0^\infty \left(\frac{\mu_{\lambda,\eta}(a)}{\lambda} + |w_s(a)|\sinh(ua)\right)a^3\,da \le \int_0^\infty \left(a + \frac{2a^2}{\lambda}\right)e^{-\eta a}\,da = \frac{1}{\eta^2} + \frac{4}{\lambda\eta^3}.$$
  Hence $M_{3,0}^{\mathrm{true}}(u) \le \frac{1}{4} + \frac{1}{2\lambda_0}$ for $u \in [u_0, U]$ ($\eta \ge 2$) and $M_{3,0}^{\mathrm{true}}(u) \le \frac{4}{9} + \frac{32}{27\lambda_0}$ for $u \in [1/2, 1]$ ($\eta \ge 3/2$).
- Using $1 - \cos\Phi_u \le \Phi_u^2/2$ and $|\sin\Phi_u| \le |\Phi_u|$ (requiring no sign assumption on $\Phi_u$), (8) yields uniformly over all $V_B(u) \ge 0$:
  $$|\Phi_u(T)| \le (\phi_{c,0} + \phi_{c,B})\tau^3 \quad \bigl(\phi_{c,B} = \tfrac{B+1}{9\sqrt{3\lambda V_{0,\mathrm{lo}}}}\bigr), \qquad T|\Phi_u(T)| \le \left(\frac{M_{3,0}^{\mathrm{true}}}{6\lambda V_{0,\mathrm{lo}}^2} + \frac{B+1}{24\lambda V_{0,\mathrm{lo}}}\right)\tau^4.$$
- For $u \in [u_0, U]$ ($P_-$), writing $f(u) = (u-1)(u+1)^2 - \beta > 0$ and $g(u) = c_1^-(u) = (3u-1)(u+1) = f'(u)$, we have $g'(u)f(u) - g(u)^2 < (u+1)^2[2(3u+1)(u-1) - (3u-1)^2] = -(u+1)^2(3u^2-2u+3) < 0$, so $c_1^-(u)/|P_-(iu)|$ is strictly decreasing on $[u_0, \infty)$ and maximized at $u = u_0 = 1+\beta$: $c_1^-(u)/|P_-(iu)| \le \frac{4+8\beta+3\beta^2}{\beta(3+4\beta+\beta^2)}$.
- For $u \in [1, U]$ ($P_+$), AM–GM gives $P_+(iu) \ge 2\sqrt{\beta(u+1)}(u-1)$, so $|c_1^+(u)|/P_+(iu) \le \frac{3u+1}{2\sqrt{\beta(u+1)}} \le \frac{4+3\delta_U}{2\sqrt{2\beta}}$ (since $(3u+1)/\sqrt{u+1}$ increases on $u \ge 1$).
- For $u \in [1/2, 1]$ ($P_+$), $V_B(u) \le V_B(1) < 10^{-6}$, $M_{3,B}(u) < 10^{-4}$, and AM–GM gives $c_1^+(u)/P_+(iu) \le \frac{2}{\sqrt{1.5\beta}}$, bounding both the $c_1^+$ and $c_3^+$ terms with the corresponding phase constant $\phi_{\mathrm{half1}}$ (built from $M_{3,0}^{\mathrm{true}} \le \frac{4}{9} + \frac{32}{27\lambda_0}$).
- Applying the same two-sided Gaussian weight enclosure $e^{-D_u(T)}(1 - E_{\mathrm{1b}}(\tau)) \ge e^{-\tau^2/2} - E_{\mathrm{1b}}(\tau)e^{-c_{q,\mathrm{1b}}\tau^2}$ on $[0, K_{1b}]$ evaluates every subtracted $\tau^2, \tau^4, \tau^6$ error term against $G_2(c_{q,\mathrm{1b}}), G_4(c_{q,\mathrm{1b}}), G_6(c_{q,\mathrm{1b}})$ (with $c_{q,\mathrm{1b}} = 0.48$).

In all three parameter sets, the resulting $c_1$ error contribution is $< 6\times 10^{-6}$ uniformly over all $V_B \ge 0$, and for the tail $T \ge T_*$ (splitting at $T_0$ and $\eta$, with $|P_\pm(T+iu)|/|P_\pm(iu)| \le 1 + \frac{5}{\beta_0}(T + T^2 + T^3)$ certified from $(2+3\delta_U)(2+\delta_U) \le 5$ and $4+3\delta_U \le 5$):
- $[T_*, T_0]$: $D_u(T) \ge 0.48\tau^2$;
- $[T_0, \eta]$: using $\mu_{\lambda,\eta}/\lambda + w_s\cosh(ua) \ge \gamma\mu_{\lambda,\eta}/\lambda + (1-\gamma)(\mu_{\lambda,\eta}/\lambda)\mathbf{1}_{[0,a_0]}$ (Lemma 1.1; on $[0, a_0]$, $aT \le a_0(2+\delta_U) < 0.1 \implies 1-\cos(aT) \ge 0.49 a^2 T^2$) and (3) for $\gamma D_\gamma(T)$ gives $D_0(T) \ge 0.43\lambda V_{0,\mathrm{lo}} T_0^2 =: D_0(T_0) > 136$. Meanwhile, for $u \in [1, U]$, Lemma 1.3 and (7) give $D_B(T) \ge \frac{e^{-\delta_U}}{108(B+1)^4}\lambda V_B(u)$, so $\sqrt{\lambda V_B(u)}e^{-D_B(T)} \le \sqrt{\frac{108 e^{\delta_U}}{2e}}(B+1)^2$ (using $\max_{t\ge 0} te^{-\alpha t^2} = (2e\alpha)^{-1/2}$). For $u \in [1/2, 1]$, `verify.py` certifies $\sqrt{\lambda V_B(1)}$ lies below the same bound (for $\mathcal{P}_{\mathrm{rate}}$, the exponent satisfies $0.75 - c_q c_B/2 < 0.25$, so this persists for all $\lambda \ge \lambda_0$).
- $[\eta, \infty)$: $D_0(T) \ge \gamma D_\gamma(T) \ge \frac{\phi(1)}{2}\gamma\lambda T$ and $D_B(T) \ge \frac{e^{-\delta_U}}{27(B+1)^2}\lambda V_B(u)$ (for $u \in [1, U]$; for $u \in [1/2, 1]$, `verify.py` certifies $\sqrt{\lambda V_B(1)}$ lies below $\sqrt{\frac{27 e^{\delta_U}}{2e}}(B+1)$).

In all three parameter sets, `verify.py` certifies $\text{main}_{\mathrm{1b}} > 1.2532 > 1.5\times 10^{-5} > \text{tail}_{\mathrm{1b}}$, proving $I_{\lambda,P_-}(u) < 0$ for $u \in [u_0, U]$ and $I_{\lambda,P_+}(u) > 0$ for $u \in [1/2, U]$.

**Regime 2 ($u \in [U, \infty)$, $\delta = u - 1 \ge \delta_U$).**
For $u \ge U$, $D_s(T) \le \lambda e^{\delta A}\min(\frac{T^2}{2}\int_{a_0}^A \frac{e^{-2a}}{2\cosh a}\,da,\ 2\int_{a_0}^A \frac{e^{-2a}}{2a^2\cosh a}\,da) \le \frac{\lambda e^{\delta A}}{a_0}\min(T^2, 1)$. Comparing with Lemma 1.3 gives $D_s(T)/D_B(T) \le \rho := \frac{27}{a_0 Q}e^{-\delta_U(B-A)} < 10^{-9}$, and identically $V_s(u) \le \frac{e^{\delta A}}{4} \le \rho V_B(u)$, $M_{3,s}(u) \le A\rho V_B(u)$. Since $V_\gamma(u) < 0.26 \le 0.01\,V_{B,U,\mathrm{lo}}$ and $M_{3,\gamma}(u) \le \frac{1}{2\eta^2} + \frac{2}{\lambda\eta^3} \le \frac{1}{8} + \frac{1}{4\lambda_0} < 0.13 \le 0.01\,V_{B,U,\mathrm{lo}}$ (by corrected (1), since $\eta > 2$), we have $(1-\rho)V_B(u) \le V(u) \le V_\gamma(u) + V_B(u) \le 1.01\,V_B(u)$ and $M_3(u) \le (B+2)V_B(u)$ (certifying $A\rho + 0.01 \le 1$).

Because Lemma 1.1 does not apply for $u > U$, eq. (6) is replaced throughout Regime 2 by variance dominance: since $D_s(T) \ge 0$, $1 - \cos(aT) \le a^2 T^2/2$, $V_s(u) \le \rho V_B(u)$, and $V_\gamma(u) > 0$, we have $V(u) \ge V_\gamma(u) + (1-\rho)V_B(u) \ge (1-\rho)(V_\gamma(u) + V_B(u))$, and hence
$$D_u(T) \le D_\gamma(T) + D_B(T) \le \frac{\lambda\bigl(V_\gamma(u) + V_B(u)\bigr)}{2}\,T^2 \le \frac{\lambda V(u)}{2(1-\rho)}\,T^2 = a_{\mathrm{hi},2}\,\tau^2, \qquad a_{\mathrm{hi},2} := \frac{1}{2(1-\rho)}, \tag{6'}$$
valid for all $u \ge U$ and all $T \in \mathbb{R}$. On $[0, T_0]$ (with $T_* = K_2/\sqrt{\lambda V(u)} \le T_0$, $K_2 = 4.5$), Lemma 1.3 and $D_s \le \rho D_B$ give
$$D_u(T) \ge (1-\rho)D_B(T) \ge \frac{47(1-\rho)}{96}\lambda V_B(u)T^2 \ge \frac{47(1-\rho)}{96\cdot 1.01}\,\tau^2 \ge c_{q,2}\,\tau^2 \qquad (c_{q,2} = 0.48).$$
Furthermore, $|c_k^\pm(u)|/|P_\pm(iu)| \le 5/\beta_0$ for all $u \ge U$ and $k \in \{1,2,3\}$ (since $\delta_U > \beta_0$ and $\beta_0 \le 1$: for $P_-$, $c_1^-/|P_-|$ decreases on $[u_0,\infty)$ to $< 5/\beta_0$, $|P_-| > \frac{3}{4}(u-1)(u+1)^2 \ge \frac{3}{2}\beta_0(u+1)$ gives $c_2^-/|P_-| \le 2/\beta_0$, and $1/|P_-| < 1/(3\beta_0)$; for $P_+$, on $[U,2]$ AM–GM gives $|c_1^+|/P_+ \le \frac{7}{2\sqrt{3\beta_0}} \le 5/\beta_0$ and $|c_2^+|/P_+ \le 5/\beta_0$, while on $[2,\infty)$ $P_+ > (u-1)^2(u+1)$ gives $|c_1^+|/P_+, |c_2^+|/P_+ < 3 < 5/\beta_0$, and $1/P_+ \le 1/\beta_0$). Applying the two-sided Gaussian weight enclosure $e^{-D_u(T)}(1 - E_2(\tau)) \ge e^{-a_{\mathrm{hi},2}\tau^2} - E_2(\tau)e^{-c_{q,2}\tau^2}$ on $[0, K_2]$ with $\mathrm{sv}_2 := (\lambda\cdot 0.99\,V_{B,U,\mathrm{lo}})^{-1/2}$ and $\phi_{c,2} := (B+2)/(6\cdot 0.99^{3/2}\sqrt{\lambda V_{B,U,\mathrm{lo}}}) < 10^{-4}$ yields the central lower bound
$$\sqrt{\frac{\pi}{4a_{\mathrm{hi},2}}} - \frac{e^{-a_{\mathrm{hi},2}K_2^2}}{2a_{\mathrm{hi},2}K_2} - \left[\frac{\phi_{c,2}^2}{2}\,G_6(c_{q,2}) + \frac{5}{\beta_0}\mathrm{sv}_2^2\,G_2(c_{q,2}) + \frac{5}{\beta_0}\mathrm{sv}_2\,\phi_{c,2}\,G_4(c_{q,2}) + \frac{5}{\beta_0}\mathrm{sv}_2^3\,\phi_{c,2}\,G_6(c_{q,2})\right].$$
On $[T_0, \eta]$ ($\eta = 2+\delta$), $D_u(T) \ge \frac{1-\rho}{108(B+1)^2}\lambda Q e^{\delta B}$, and the upper-bound exponent decreases strictly in $\delta \ge \delta_U$, staying below $-10^{17}$. On $[\eta, \infty)$, $D_u(T) \ge \frac{\phi(1)}{2}\lambda T + \frac{1-\rho}{27}\lambda Q e^{\delta B}$ gives an even smaller bound. Thus `verify.py` certifies $\text{main}_2 > 1.2533 > 1.4\times 10^{-5} > \text{tail}_2$, proving $I_{\lambda,P_-}(u) < 0$ and $I_{\lambda,P_+}(u) > 0$ for all $u \ge U$.

Combining Regimes 1a, 1b, 2 with $v'(u) = V(u) > 0$ on $[u_*, \infty)$ and $v(u) \to +\infty$ as $u \to +\infty$ yields $f_+(r) > 0$ for all $r \ge r_* := e^{v(u_*)}$ and $f_-(r) < 0$ for all $r \ge R_d := e^{v(u_0)}$.

**Regime 3 ($r \in [0, r_*]$, proving $f_+(r) > 0$).**
Set $m_* = 800$ for $\mathcal{P}_{\mathrm{KL}}$ and $\mathcal{P}_{0.600}$, and set $m_*(\lambda) := \lceil 800 + \ln(\lambda/\lambda_0)\rceil$ for $\mathcal{P}_{\mathrm{rate}}$ ($\lambda \ge \lambda_0 = 10^{26}$), so $800 + \ln(\lambda/\lambda_0) \le m_*(\lambda) \le 801 + \ln(\lambda/\lambda_0)$. Put $u_* = -1 + 2m_*/\lambda$, $N = 6m_*$, $p = N + 1/2$, and $\kappa = 1 + 2p/\lambda$. In all three parameter sets, $2p/\lambda \le \delta_U$ (hence $\kappa \le U$; for $\mathcal{P}_{\mathrm{rate}}$, $2p/\lambda^{3/4}$ decreases strictly for $\lambda \ge \lambda_0$). For any $q' \in [0, \kappa]$ and $s \in \mathbb{R}$, applying Lemma 1.1 at $u = q' \le \kappa \le U$, using $w_B \ge 0$, and noting $\mu_{\lambda,1+q'}(a) \le \frac{\lambda}{2a^2}e^{-a}(1+2a/\lambda) \le \frac{\lambda}{2a^2}$ (valid for $\lambda \ge 2$ since $e^a \ge 1+a \ge 1+2a/\lambda$ and $x/(1-e^{-x}) \le 1+x$) give
$$\lambda\bigl[\operatorname{Re} h(s/\lambda - iq') - h(iq')\bigr] \le \int_{a_0}^A \lambda|w_s(a)|\cosh(q'a)(1-\cos(as/\lambda))\,da \le \frac{(1-\gamma)\lambda}{2}\int_0^\infty \frac{1-\cos(as/\lambda)}{a^2}\,da = (1-\gamma)\frac{\pi|s|}{4}.$$
Combined with the Stirling decay $e^{-\pi|s|/4}$ of $|\Gamma((\lambda(1-q')-is)/2)|$, the vertical sides vanish as $|s|\to\infty$, justifying shifting the Mellin contour for $f_+(r)$ down to $t = s - i(\lambda+2p)$. With $H(u) := \int_0^\infty w(a)a\sinh(ua)\,da$ (so $H(1) = i h'(i)$), set $y := \pi e^{2H(1)} r^2$ and $\phi_0(z) := \exp(\lambda[h(i(1+2z/\lambda)) - h(i)] - 2z H(1))$. The residues at $t = -i(\lambda+2n)$ ($0 \le n \le N$) give
$$\frac{f_+(r)}{f_+(0)} = \sum_{n=0}^N \frac{(-y)^n}{n!}\,\phi_0(n)\,q(n) + R_{\lambda,p}(r), \qquad q(n) := \frac{P_+(-i(1+2n/\lambda))}{\beta} = 1 - \frac{8n}{\beta\lambda} - \frac{16n^2}{\beta\lambda^2} - \frac{8n^3}{\beta\lambda^3}. \tag{9}$$
For $r \in [0, r_*]$, since $H(u)$ is odd and $H_s'(u) < 0$, we have $H(u_*) + H(1) = H(1) - H(1-2m_*/\lambda) \le \frac{2m_*}{\lambda} V_B(1)$, so by (4),
$$0 \le y \le y_* := m_*\exp\!\left(-\frac{1}{2m_*} + \frac{4m_*}{\lambda}V_B(1)\right) \le m_*, \qquad N = 6m_* \ge 6y_*.$$
(For $\mathcal{P}_{\mathrm{rate}}$, `verify.py` certifies $8(801)^2 V_B(1)/\lambda_0 \le 1$ and $\frac{2}{801} + \frac{2}{\ln\lambda_0} < \frac{1}{2} + c_q c_B$, ensuring $\frac{4m_*}{\lambda}V_B(1) \le \frac{1}{2m_*}$ and hence $y_* \le m_*$ for all $\lambda \ge \lambda_0$.)

Let $R_\phi := \sqrt{\lambda}/2$ and $r_{\max} := N + R_\phi$ (with $N + 1 < R_\phi$). For $|z| \le r_{\max}$, writing $s = 2z/\lambda$ ($|s| \le s_{\max} = 2r_{\max}/\lambda < 0.1$) and using $|\cosh((1+s)a) - \cosh a - sa\sinh a| \le \frac{|s|^2 a^2}{2} e^{|s|a}\cosh a$ gives
$$\sup_{|z|\le r_{\max}} |\phi_0(z)| \le C_0 := \exp\!\left(\frac{r_{\max}^2}{\lambda(2 - s_{\max})} + \frac{2r_{\max}^2}{\lambda} Q(B+1)^2 e^{s_{\max}(B+1)}\right) < 1.14.$$
Write $q(n) = 1 - a_1 n - a_2 n(n-1) - a_3 n(n-1)(n-2)$ in falling factorials with $a_1 = \frac{8}{\beta\lambda} + \frac{16}{\beta\lambda^2} + \frac{8}{\beta\lambda^3}$, $a_2 = \frac{16}{\beta\lambda^2} + \frac{24}{\beta\lambda^3}$, $a_3 = \frac{8}{\beta\lambda^3}$. For each $j \in \{0,1,2,3\}$ and $M = N - j$, applying the exact finite Newton forward-difference identity $f_j(m) = \sum_{k=0}^m \binom{m}{k}(\Delta^k f_j)(0)$ to $f_j(m) := \phi_0(m+j)$ yields
$$\sum_{m=0}^M \frac{(-y)^m}{m!} f_j(m) = e^{-y}\sum_{k=0}^M \frac{(-y)^k}{k!}(\Delta^k f_j)(0) - \sum_{k=0}^M \frac{(-y)^k}{k!}(\Delta^k f_j)(0)\sum_{\ell=M-k+1}^\infty \frac{(-y)^\ell}{\ell!}.$$
By the mean value theorem and Cauchy's integral formula on $|z - (x+j)| = R_\phi$ (contained in $|z| \le r_{\max}$ for $x \in [0, M]$), $|(\Delta^k f_j)(0)| \le k!\, C_0 / R_\phi^k$. Using $\bigl|\sum_{\ell=L}^\infty \frac{(-y)^\ell}{\ell!}\bigr| \le e^y \frac{y^L}{L!}$ and $(M+1)/R_\phi < 1$ (so the tail ratio of consecutive $k$-terms is $\frac{M-k+1}{R_\phi} \le \frac{M+1}{R_\phi} < 1$), we obtain for $j = 0$ (where $f_0(0) = 1$):
$$\left|e^y \sum_{n=0}^N \frac{(-y)^n}{n!}\phi_0(n) - 1\right| \le C_0\frac{y_*/R_\phi}{1 - y_*/R_\phi} + \frac{C_0 e^{2y_*} y_*^{N+1}}{(N+1)!\,(1 - (N+1)/R_\phi)},$$
and for $j \in \{1,2,3\}$ the same bound with $C_0/(1 - y_*/R_\phi)$ and $N-2$ in place of $N+1$ (since $M + 1 = N - j + 1 \ge N - 2$).

Finally, on the shifted contour $t = s - i(\lambda+2p)$, Euler reflection and the Gamma product formula give $|\Gamma(-p-is/2)| = \frac{\pi}{\cosh(\pi s/2)|\Gamma(p+1+is/2)|} \le \frac{2\pi}{\Gamma(p+1)}e^{-\pi|s|/4}$ (since $\sqrt{\prod_{k=0}^\infty (1 + \frac{s^2}{4(p+1+k)^2})} \le \sqrt{\frac{\sinh(\pi|s|/2)}{\pi|s|/2}} \le e^{\pi|s|/4}$). Since $2p/\lambda \le s_{\max}$, $\phi_0(p) \le C_0$, and thus
$$e^y |R_{\lambda,p}(r)| \le \frac{C_0}{2}\,\frac{e^{y_*} y_*^p}{\Gamma(p+1)}\int_{\mathbb{R}} e^{-\gamma\pi|s|/4}\frac{|P_+(s/\lambda - i\kappa)|}{\beta}\,ds.$$
In all three parameter sets, `verify.py` certifies $|e^y f_+(r)/f_+(0) - 1| < 0.0002 < 1$, proving $f_+(r) > 0$ for all $r \in [0, r_*]$.

**Monotonicity for all $\lambda \ge \lambda_0$.** For $\mathcal{P}_{\mathrm{KL}}$ and $\mathcal{P}_{0.600}$, every inequality in Regimes 1a–3 improves monotonically as $\lambda$ increases above $\lambda_0$ (with $m_* = 800, N = 4800$, $\gamma, \beta, V_B, Q, \rho$ fixed, and $D_0(T_0), \lambda V_0, R_\phi$ growing with $\lambda$). For $\mathcal{P}_{\mathrm{rate}}$, `verify.py` explicitly certifies all monotonicity conditions for $\lambda \ge \lambda_0 = 10^{26}$ ($d \ge 2\times 10^{26}$):
- $1 + \text{exp}_{I_B}\ln\lambda_0 < 0$, $2 + \text{exp}_{V_B(1)}\ln\lambda_0 < 0$, $3 + (\frac{3}{4} - c_q c_B)\ln\lambda_0 < 0$, $c_B\lambda_0^{1/4} > 1$, $\frac{6}{6(801)+0.5} < \frac{3}{4}$, $\frac{3}{4} - \frac{c_q c_B}{2} < \frac{1}{4}$, $1 - \frac{1}{4}\ln\lambda_0 < 0$, $\frac{13}{4} - \frac{3}{4}z_{0,\mathrm{1a}} < 0$, and $(\frac{1}{4} - \frac{2}{\ln\lambda_0})D_0(T_0) > 2$;
- In Regime 3, with $m_*(\lambda) = \lceil 800 + \ln(\lambda/\lambda_0)\rceil = 800 + k$ ($k \ge \ln(\lambda/\lambda_0)$), the upper bounds on $C_0$, $y_*/R_\phi$, $(N+1)/R_\phi$, and $q$-error decrease strictly for $\lambda \ge \lambda_0$ (using $m_*(\lambda) \le 801 + \ln(\lambda/\lambda_0)$); in the Euler tail, each step $m_* \to m_*+1$ changes $2m_* + (6m_*-2)\ln m_* - \ln\Gamma(6m_*-1)$ by $< 8 + 6\ln\frac{801}{4799} < -2.7 < 0$; and in the contour remainder, the integral $\int_{\mathbb{R}} e^{-\gamma\pi|s|/4}|P_+(s/\lambda-i\kappa)|/\beta\,ds$ grows at most by $(\lambda/\lambda_0)^{1/4}$ (since $6/(6(801)+0.5) < 1/2$ makes every non-leading term strictly decrease), whereas each step $m_* \to m_*+1$ changes $m_* + (6m_*+0.5)\ln m_* - \ln\Gamma(6m_*+1.5)$ by $< 1 + 6 + \frac{0.5}{800} + 6\ln\frac{801}{4801.5} < -3.7$, giving net change $\le (-3.7 + 0.25)k < -3k \le 0$ for all $\lambda \ge \lambda_0$. (Directly evaluated in `verify.py`: $\ln|e^y R_{\lambda,p}| \le -2991.57$ at $\lambda = 10^{26}$, $-10844.0$ at $10^{1000}$, $-43088.5$ at $10^{5000}$, and $-51146.7$ at $10^{6000}$.)

**Density conversion.** For $F(x) = f_-(R_d x) \in \mathcal{A}_d$, $\Delta_d \le \mathrm{LP}_d \le v_d(R_d/2)^d$. By Binet's theorem ($\Gamma(c+1) > \sqrt{2\pi c}(c/e)^c$, $c = d/2$), $v_d(\sqrt{d}/(2\pi))^d < (\pi d)^{-1/2}(e/(2\pi))^{d/2}$. Multiplying by $(R_d\pi/\sqrt{d})^d \le e^{d\delta_{\mathrm{ub}}}$ and taking $-\log_2(\cdot)/d$ gives all three assertions of Theorem 1. $\square$

---

## 4. Complete Proof of Theorem 2

### 4.1 Proof of Part (1) (Exact closed forms)

Let $\eta \in (0, 2)$, $\sigma = 1 - \eta$, $\theta = \pi(1+\sigma)/2 = \pi - \pi\eta/2$. Then $p_\sigma(u) = \frac{\sin(\pi\eta/2)}{\eta(\cosh(\pi u) + \cos(\pi\eta/2))}$ is positive, even, strictly decreasing on $(0,\infty)$, and integrates to $1$. For $t > 0$, integrate $p_\sigma(u)e^{itu}$ around the rectangle $[-R, R] \times [0, 2i]$ and let $R \to \infty$. Inside the strip $0 < \operatorname{Im} u < 2$, $\cosh(\pi u) + \cos(\pi\eta/2)$ has two simple zeros at $u_1 = i(1-\eta/2)$ and $u_2 = i(1+\eta/2)$, with derivatives $\pi\sinh(\pi u_1) = i\pi\sin(\pi\eta/2)$ and $\pi\sinh(\pi u_2) = -i\pi\sin(\pi\eta/2)$. By the residue theorem,
$$(1 - e^{-2t})\,\widehat{p_\sigma}(t) = \frac{2\pi i\,\sin(\pi\eta/2)}{\eta\cdot i\pi\sin(\pi\eta/2)}\bigl(e^{-(1-\eta/2)t} - e^{-(1+\eta/2)t}\bigr) = \frac{4}{\eta}e^{-t}\sinh(\eta t/2).$$
Since $1 - e^{-2t} = 2e^{-t}\sinh t$, dividing gives $\widehat{p_\sigma}(t) = \frac{\sinh(\eta t/2)}{(\eta/2)\sinh t}$ for $t > 0$, and by evenness and continuity for all $t \in \mathbb{R}$.

For $x > 0$, differentiating $I_\sigma(x) = \int_{\mathbb{R}} p_\sigma(u)\ln\sqrt{x^2+u^2}\,du$ and applying $\frac{x}{x^2+u^2} = \int_0^\infty e^{-xt}\cos(tu)\,dt$ with Fubini gives
$$I_\sigma'(x) = \int_0^\infty e^{-xt}\widehat{p_\sigma}(t)\,dt = \frac{1}{\eta}\int_0^\infty \frac{e^{-(x+1-\eta/2)t} - e^{-(x+1+\eta/2)t}}{1 - e^{-2t}}\cdot 2\,dt = \frac{1}{\eta}\left[\psi\!\left(\frac{x+1+\eta/2}{2}\right) - \psi\!\left(\frac{x+1-\eta/2}{2}\right)\right],$$
using the digamma integral $\psi(z) - \psi(w) = \int_0^\infty \frac{e^{-ws} - e^{-zs}}{1-e^{-s}}\,ds$ ($s = 2t$). Integrating in $x$ gives $I_\sigma(x) = \frac{2}{\eta}\ln\frac{\Gamma((x+1+\eta/2)/2)}{\Gamma((x+1-\eta/2)/2)} + C_\sigma$. As $x \to \infty$, $\ln\frac{\Gamma(y+\alpha)}{\Gamma(y-\alpha)} = 2\alpha\psi(y) + O(y^{-2}) = 2\alpha\ln y + O(y^{-1})$, so with $y = (x+1)/2$ and $\alpha = \eta/4$, the first term equals $\ln\frac{x+1}{2} + o(1) = \ln x - \ln 2 + o(1)$. Since $I_\sigma(x) = \ln x + o(1)$, we get $C_\sigma = \ln 2$, and dominated convergence extends the formula to $x = 0$.

For $J_\sigma = -\int_0^1 I_\sigma(x)\,dx$, substituting $y = (x+1)/2 \in [1/2, 1]$ and expanding $\ln\Gamma(y+\alpha) - \ln\Gamma(y-\alpha) = 2\sum_{k=0}^\infty \frac{\alpha^{2k+1}}{(2k+1)!}\psi^{(2k)}(y)$ ($\alpha = \eta/4 < 1/2$, uniformly convergent on $[1/2, 1]$ since the nearest pole is at $y = 0$ and $|\alpha| < 1/2$!) yields
$$J_\sigma = -\ln 2 - \frac{4}{\eta}\cdot 2\sum_{k=0}^\infty \frac{(\eta/4)^{2k+1}}{(2k+1)!}\bigl[\psi^{(2k-1)}(1) - \psi^{(2k-1)}(1/2)\bigr].$$
The $k = 0$ term is $-\ln 2 - 2\ln\frac{\Gamma(1)}{\Gamma(1/2)} = \ln\frac{\pi}{2}$. For $k \ge 1$, the polygamma series $\psi^{(2k-1)}(z) = (2k-1)!\sum_{n=0}^\infty (n+z)^{-2k}$ gives $\psi^{(2k-1)}(1/2) - \psi^{(2k-1)}(1) = (2k-1)!(2^{2k}-2)\zeta(2k)$, yielding
$$J_\sigma = \ln\frac{\pi}{2} + \sum_{k=1}^\infty \frac{2^{2k}-2}{k(2k+1)\,4^{2k}}\,\zeta(2k)\,\eta^{2k}.$$
For $E_\sigma(0) = \frac{1}{2}(I_\sigma(1) - I_\sigma(0))$, direct substitution into $I_\sigma$ gives the stated Gamma ratio; as $\eta \downarrow 0$, it tends to $\frac{1}{2}(\psi(1) - \psi(1/2)) = \ln 2$. Notice also that $\ln\frac{\Gamma(1+t)\Gamma(1/2-t)}{\Gamma(1-t)\Gamma(1/2+t)} = 2\sum_{k=0}^\infty \frac{t^{2k+1}}{(2k+1)!}(\psi^{(2k)}(1) - \psi^{(2k)}(1/2))$, and since $\psi^{(2k)}(z) = -(2k)!\sum_{n=0}^\infty (n+z)^{-2k-1}$ is strictly increasing on $(0,\infty)$, every coefficient is strictly positive; hence $E_\sigma(0)$ is strictly increasing in $\eta \in (0, 2)$!

For $F_\sigma(a) - F_\sigma(0)$: write $f_0(v) = \int_0^1 \ln\sqrt{x^2+v^2}\,dx$. For $x > 0$ and $a \in \mathbb{R}$, $\int_{\mathbb{R}} p_\sigma(u)\ln\frac{\sqrt{x^2+(a-u)^2}}{\sqrt{x^2+u^2}}\,du = \int_0^\infty (1 - \cos(at))\widehat{p_\sigma}(t)\frac{e^{-xt}}{t}\,dt$ (verified by differentiating in $a$: $\frac{\partial}{\partial a}\int_{\mathbb{R}} p_\sigma(u)\ln\sqrt{x^2+(a-u)^2}\,du = \int_{\mathbb{R}} p_\sigma(u)\frac{a-u}{x^2+(a-u)^2}\,du = \int_0^\infty e^{-xt}\widehat{p_\sigma}(t)\sin(at)\,dt$ by Parseval, and integrating from $0$ to $a$). Integrating $x \in [0, 1]$ by Tonelli gives
$$F_\sigma(a) - F_\sigma(0) = \int_0^\infty (1 - \cos(at))\,\frac{\sinh(\eta t/2)}{(\eta/2)\sinh t}\,\frac{1 - e^{-t}}{t^2}\,dt.$$
Since $\frac{\sinh(\eta t/2)}{\eta t/2} \ge 1$ for all $t > 0, \eta > 0$, we get $F_\sigma(a) - F_\sigma(0) \ge G(a) := \int_0^\infty (1-\cos(at))\frac{1-e^{-t}}{t\sinh t}\,dt$. Differentiating gives $G'(a) = \int_0^\infty \sin(at)\frac{2}{e^t+1}\,dt = 2\sum_{k=1}^\infty (-1)^{k-1}\frac{a}{a^2+k^2} = \frac{1}{a} - \frac{\pi}{\sinh(\pi a)}$ (by the partial-fraction expansion of $\operatorname{csch}$). Integrating from $0$ to $|a|$ yields $G(a) = \ln\!\bigl(\frac{\pi|a|/2}{\tanh(\pi|a|/2)}\bigr)$.

### 4.2 Proof of Part (2) (Positive-definite Binet decomposition)

With $y = 2\lambda u$ and $b = |y|/2 = \lambda|u| > 0$, $|\Gamma(-ib)| = \sqrt{\frac{\pi}{b\sinh(\pi b)}}$ gives
$$\ln|\Gamma(-ib)| = \frac{1}{2}\ln(2\pi) - \frac{1}{2}\ln(\lambda|u|) - \frac{\pi\lambda|u|}{2} - \frac{1}{2}\ln(1 - e^{-2\pi\lambda|u|}).$$
By Binet's integral formula on $\operatorname{Re} z = \lambda > 0$,
$$\operatorname{Re}\ln\Gamma(\lambda + i\lambda u) = \left(\lambda - \tfrac{1}{2}\right)\tfrac{1}{2}\ln(\lambda^2(1+u^2)) - \lambda u\arctan u - \lambda + \tfrac{1}{2}\ln(2\pi) + B_\lambda(2\lambda u),$$
where $B_\lambda(y) = \int_0^\infty \bigl(\frac{1}{2}-\frac{1}{t}+\frac{1}{e^t-1}\bigr)\frac{e^{-\lambda t}}{t}\cos(yt/2)\,dt$. Substituting both into $h_\lambda(2\lambda u)$ and using $\frac{1}{2}\ln(1+u^2) + u\arctan u = f_0(u) + 1 + \frac{\pi}{2}|u|$ cancels $\frac{1}{2}\ln(2\pi)$, $\frac{1}{2}\ln\lambda$, $\lambda$, and $\frac{\pi\lambda|u|}{2}$ identically, leaving the exact stated identity.

To prove $B_\lambda(y) > 0$ for all $\lambda > 0$ and all $y \in \mathbb{R}$, recall the partial-fraction expansion $\frac{1}{2} - \frac{1}{t} + \frac{1}{e^t-1} = \frac{1}{2}\coth(t/2) - \frac{1}{t} = \sum_{k=1}^\infty \frac{2t}{t^2 + 4\pi^2 k^2}$. Dividing by $t$ and using evenness in $t$ (with Tonelli/dominated convergence justified by $\sum_{k=1}^\infty \int_{\mathbb{R}} \frac{e^{-\lambda|t|}}{t^2+4\pi^2 k^2}\,dt < \infty$):
$$B_\lambda(y) = \sum_{k=1}^\infty \int_{\mathbb{R}} \frac{e^{-\lambda|t|}}{t^2 + 4\pi^2 k^2}\,e^{-iyt/2}\,dt = \sum_{k=1}^\infty \frac{1}{2\pi}\int_{\mathbb{R}} \frac{2\lambda}{\xi^2+\lambda^2}\cdot \frac{1}{2k}\,e^{-2\pi k|y/2 - \xi|}\,d\xi > 0,$$
as a convergent sum of convolutions of two strictly positive integrable kernels. $\square$

### 4.3 Proof of Part (3) (Explicit all-dimensional lower bounds)

Let $d \ge 2$, $\lambda = d/2$, $\varsigma \in \{-1, +1\}$, and $0 \neq g \in \mathcal{S}_{\mathrm{rad}}(\mathbb{R}^d;\mathbb{R})$ with $\hat g = \varsigma g$, $g(0) = 0$, and $g(x) \ge 0$ for $|x| \ge R = c\sqrt{d} = \frac{1+\delta}{\pi}\sqrt{d}$ ($\delta \ge 0$). Set $\varphi(v) = \frac{S_d}{\|g\|_1}(Re^v)^{2\lambda} g(Re^v)$ and $Z(t) = \frac{S_d}{\|g\|_1}R^{\lambda+it}X_g(t)$ as in OpenAI (2026, Ch. 1, (12)), so that $Z(y + i\lambda) = \int_{\mathbb{R}} \varphi(v) e^{-iyv}\,dv$ (via the shift $t \mapsto y + i\lambda$). Then $\|\varphi\|_1 = 1$, $\int_{\mathbb{R}} \varphi = 0$, and $\varphi \ge 0$ on $[0,\infty)$, so $\int_{-\infty}^0 |\varphi(v)|\,dv \ge \frac{1}{2}$. For any $\eta \in (0, 2)$ and $\sigma = 1 - \eta$, the strip Poisson bound (OpenAI 2026, Ch. 1, Lemma 3.2) and Fourier inversion on $\operatorname{Im} t = \sigma\lambda$ (i.e. $y = s - i\eta\lambda$, giving $e^{-\eta\lambda v}\varphi(v) = \frac{1}{2\pi}\int_{\mathbb{R}} Z(s+i\sigma\lambda)e^{isv}\,ds$, integrated over $v \in (-\infty, 0]$; substituting $s = 2\lambda a$) yield
$$\frac{1}{2} \le \int_{-\infty}^0 |\varphi(v)|\,dv \le \frac{1}{2\pi\eta\lambda}\int_{\mathbb{R}} e^{H_\sigma(s)}\,ds = \frac{1}{\pi\eta}\int_{\mathbb{R}} e^{H_\sigma(2\lambda a)}\,da,$$
where $H_\sigma(2\lambda a) = \frac{\eta}{2}\int_{\mathbb{R}} p_\sigma(u) h_\lambda(2\lambda(a-u))\,du$.

Applying Part (2) and dropping $-B_\lambda < 0$:
$$H_\sigma(2\lambda a) \le \frac{\eta}{2}\Bigl[\lambda\bigl(\ln(2\pi c^2) + J_\sigma - (F_\sigma(a) - F_\sigma(0))\bigr) + E_\sigma(a) + R_{\sigma,\lambda}(a)\Bigr],$$
where $E_\sigma(a) = \frac{1}{2}\int_{\mathbb{R}} p_\sigma(u)\ln\frac{\sqrt{1+(a-u)^2}}{|a-u|}\,du \le E_\sigma(0)$ and $R_{\sigma,\lambda}(a) = -\frac{1}{2}\int_{\mathbb{R}} p_\sigma(u)\ln(1 - e^{-2\pi\lambda|a-u|})\,du \le R_{\sigma,\lambda}(0)$ (both kernels are nonnegative, even, and decreasing on $(0,\infty)$, so their convolution with the nonnegative, even, decreasing density $p_\sigma$ is maximized at $a = 0$). Furthermore,
$$R_{\sigma,\lambda}(0) = -\int_0^\infty p_\sigma(u)\ln(1-e^{-2\pi\lambda u})\,du \le p_\sigma(0)\int_0^\infty -\ln(1-e^{-2\pi\lambda u})\,du = \frac{\pi\tan(\pi\eta/4)}{12\eta\lambda}$$
(using $p_\sigma(0) = \frac{\sin(\pi\eta/2)}{\eta(1+\cos(\pi\eta/2))} = \frac{\tan(\pi\eta/4)}{\eta}$ and $\int_0^\infty -\ln(1-e^{-x})\,dx = \zeta(2) = \pi^2/6$).

Applying $F_\sigma(a) - F_\sigma(0) \ge \ln\frac{\pi|a|/2}{\tanh(\pi|a|/2)}$ from Part (1), setting $k := \eta\lambda/2$, and substituting $x = \pi a/2$ gives, for every $k > 1$:
$$\frac{1}{2} \le \frac{4\,e^{H_0}}{\pi^2\eta}\,I(k), \qquad I(k) := \int_0^\infty \left(\frac{\tanh x}{x}\right)^k dx, \tag{10}$$
with $H_0 := \frac{\eta}{2}\bigl[\lambda(2\ln(1+\delta) + J_\sigma - \ln\frac{\pi}{2}) + E_\sigma(0) + \frac{\pi\tan(\pi\eta/4)}{12\eta\lambda}\bigr]$. Any choice of $\eta \in (0, 2)$ making the right-hand side of (10) strictly less than $1/2$ yields a contradiction, forcing $R > \frac{1+\delta}{\pi}\sqrt{d}$ for all radial Schwartz eigenfunctions, hence (by the $L^1$ radial Schwartz approximation in OpenAI 2026, Ch. 1, §2.1 & Proposition 3.7) $A_+(d) \ge \frac{1+\delta}{\pi}\sqrt{d}$, and by Proposition A.1 and Theorem 3.8, $r_{\mathrm{CE}}(d) \ge A_-(d) > A_+(d) \ge \frac{1+\delta}{\pi}\sqrt{d}$. (In fact, since the right-hand side of (10) is strictly less than $1/2$ at $\delta$ and continuous in $\delta$, strict inequality $A_+(d) > \frac{1+\delta}{\pi}\sqrt{d}$ also holds.)

To bound $I(k)$ rigorously:
- For specific $k$ (used on $110 \le d \le 1999$), since $x \mapsto (\tanh x/x)^k$ is strictly decreasing on $(0,\infty)$ and $\le x^{-k}$, any partition $0 = x_0 < \cdots < x_m = X$ gives $I(k) \le \sum_{i=0}^{m-1} (x_{i+1}-x_i)(\tanh x_i/x_i)^k + X^{1-k}/(k-1)$.
- For all $k \ge k_{\mathrm{lo}}$ (with $k_{\mathrm{lo}}^{-1/6} \le 0.6$), consider the alternating Bernoulli series
  $$\ln\frac{x}{\tanh x} = \sum_{n=1}^\infty (-1)^{n-1}\frac{2^{2n}(2^{2n-1}-1)|B_{2n}|}{n(2n)!}\,x^{2n} = \frac{x^2}{3} - \frac{7x^4}{90} + \frac{62x^6}{2835} - \cdots \qquad (0 < x < \pi/2),$$
  obtained by integrating $\frac{1}{x} - \frac{2}{\sinh 2x}$. Its consecutive term-magnitude ratio satisfies $\frac{a_{n+1}}{a_n} = \frac{4n(2^{2n+1}-1)|B_{2n+2}|}{(n+1)(2^{2n-1}-1)(2n+2)(2n+1)|B_{2n}|}x^2$. Using the exact identity $|B_{2n}| = \frac{2(2n)!\,\zeta(2n)}{(2\pi)^{2n}}$, this simplifies to
  $$\frac{a_{n+1}}{a_n} = \frac{n}{n+1}\cdot\frac{2^{2n+1}-1}{2^{2n-1}-1}\cdot\frac{\zeta(2n+2)}{\zeta(2n)}\left(\frac{x}{\pi}\right)^2 < \frac{2^{2n+1}-1}{2^{2n-1}-1}\left(\frac{x}{\pi}\right)^2 \le \frac{7}{1}\left(\frac{0.6}{\pi}\right)^2 < 0.26 < 1$$
  for all $n \ge 1$ and all $x \in (0, 0.6]$ (since $\zeta(2n+2) < \zeta(2n)$ and $\frac{2^{2n+1}-1}{2^{2n-1}-1} = 4 + \frac{3}{2^{2n-1}-1} \le 7$ for all $n \ge 1$). Therefore by the alternating series test, $\ln(x/\tanh x) \ge \frac{x^2}{3} - \frac{7x^4}{90} \ge cx^2$ holds unconditionally for all $x \in [0, x_0]$ ($x_0 = k_{\mathrm{lo}}^{-1/6} \le 0.6$, $c = \frac{1}{3} - \frac{7}{90}x_0^2$). Setting $u = k^{-1/6} \le x_0$ and splitting $[0,\infty) = [0,u] \cup [u,2] \cup [2,\infty)$ gives
  $$\sqrt{k}\,I(k) \le \sqrt{\frac{\pi}{4c}} + 2\sqrt{k_{\mathrm{lo}}}\,e^{-c k_{\mathrm{lo}}^{2/3}} + \frac{2\sqrt{k_{\mathrm{lo}}}\,2^{-k_{\mathrm{lo}}}}{k_{\mathrm{lo}}-1} =: C_I$$
  for all $k \ge k_{\mathrm{lo}}$ (since $\sqrt{k}\,e^{-ck^{2/3}}$ decreases when $ck_{\mathrm{lo}}^{2/3} > 1$).

Setting $\eta = A_s\lambda^{-1/3}$ ($A_s = 2.29$) and $\delta = c_0\pi d^{-2/3} = c_0\pi 2^{-2/3}\lambda^{-2/3}$, using the strict monotonicity of $(J_{1-\eta} - \ln(\pi/2))/\eta^2$, $E_{1-\eta}(0)$, and $\tan(\pi\eta/4)/\eta$ in $\eta \in (0, 2)$ and $\ln(1+\delta) \le \delta$, the factor $\lambda$ cancels completely in $\frac{4\sqrt{2}\,C_I}{\pi^2 A_s^{3/2}} e^{H_{0,\mathrm{hi}}}$. As $\lambda \to \infty$, $C_I \to \sqrt{3\pi}/2$, $C_J \to \pi^2/144$, $E_{\mathrm{hi}} \to \ln 2$, $R_{\mathrm{hi}} \to 0$, and the threshold condition reduces to $g(A_s) > \delta\lambda^{2/3}/A_s$, where $g(A) = -\frac{\pi^2}{288}A^2 + \frac{3\ln A + C_1}{2A}$ ($C_1 = \ln(\pi^3/96)$). Note that $2A^2 g'(A) = -\frac{\pi^2}{72}A^3 + 3 - 3\ln A - C_1$ satisfies $(2A^2 g'(A))' = -\frac{\pi^2}{24}A^2 - \frac{3}{A} < 0$ for all $A > 0$, tending to $+\infty$ as $A \downarrow 0$ and $-\infty$ as $A \to \infty$; hence $g$ attains its unique global maximum on $(0,\infty)$ at $A_* = 2.28952018333777858\ldots$, giving $c_0^{\mathrm{opt}} = \frac{2^{2/3}}{\pi}g(A_*) = 0.05873821573072890\ldots$.

In `verify.py`:
- 129 certified monotone dimension blocks cover $110 \le d \le 1999$ at $\delta = 0$, and the uniform formula covers all $d \ge 2000$ at $\delta = 0$ ($\mathrm{RHS} < 0.4294 < 0.5$);
- $c_0 = 0.050$ holds for all $d \ge 50{,}000$ ($\mathrm{RHS} < 0.49984 < 0.5$);
- $c_0 = 0.055$ holds for all $d \ge 1{,}000{,}000$ ($\mathrm{RHS} < 0.49959 < 0.5$).

Finally, applying Binet's upper bound $\Gamma(c+1) \le \sqrt{2\pi c}(c/e)^c e^{1/(12c)}$ ($c = d/2$) and $\ln(1+x) \ge x - x^2/2$ ($x \ge 0$) converts $r_{\mathrm{CE}}(d) \ge \frac{\sqrt{d}}{\pi} + c_0 d^{-1/6}$ into the certified lower bounds on $\mathrm{LP}_d$ and upper bounds on $a_d^{\mathrm{LP}}$ (checked verbatim in `verify.py`: $0.157$ and $0.226$ for $d \ge 50{,}000$; $0.1727$ and $0.249$ for $d \ge 1{,}000{,}000$). $\square$

---

## 5. Honest Scope and Open Problem

- This work does **not** prove convergence of $a_d = -\log_2(\Delta_d)/d$, nor does it narrow the asymptotic gap $[\alpha_*, 1] = [0.6044005442916777\ldots, 1]$ between the best known upper and lower bounds on $\Delta_d$.
- All bounds in Theorem 1 are two-point Cohn–Elkies LP bounds; beating $\alpha_*$ requires going beyond two-point LP.
- In Theorem 1(c), the rate exponent is $d^{-1/4}$ (while Lewis 2026 shows the optimal Cohn–Elkies rate is $\Theta(d^{-2/3})$ with ineffective constants). Making Lewis's Airy-order $d^{-2/3}$ upper bound effective—and closing the gap between $d_0 = 2\times 10^{14}$ and the empirical crossing dimension $d \approx 1.8\times 10^4$—remain natural next targets.
- All computations are certified with outward-rounded `flint.arb` ball arithmetic (`ctx.dps = 80`) by running `sh verify.sh`.

## References

1. OpenAI, *Ten Advances in Mathematics and Theoretical Computer Science*, updated August 6, 2026, Chapters 1 and 2 (`https://cdn.openai.com/pdf/ten-proofs-oai.pdf`).
2. H. Cohn and N. Elkies, *New upper bounds on sphere packings. I*, Ann. of Math. **157** (2003), 689–714.
3. G. A. Kabatiansky and V. I. Levenshtein, *On bounds for packings on a sphere and in space*, Problems Inform. Transmission **14** (1978), 1–17.
4. H. Cohn and Y. Zhao, *Sphere packing bounds via spherical codes*, Duke Math. J. **163** (2014), 1965–2002.
5. H. Cohn, *A conceptual breakthrough in sphere packing*, Notices Amer. Math. Soc. **64** (2017), 102–115 (`https://doi.org/10.1090/noti1474`).
6. M. Campos, M. Jenssen, M. Michelen, and J. Sahasrabudhe, *A new lower bound for sphere packing*, arXiv:2312.10026 (2023).
7. B. Klartag, *Lattice packing of spheres in high dimensions using a stochastically evolving ellipsoid*, arXiv:2504.05042 (2025).
8. J. Sahasrabudhe, *Probabilistic combinatorics at exponentially small scales*, Proc. ICM 2026, arXiv:2512.15077 (2025).
9. N. Gargava, M. Gröbner, and M. Simkin, *A cyclotomic gluing construction for lattice sphere packings*, arXiv:2610.12619 (2026).
10. A. Salmon, *The rate of the Delsarte bound for binary codes and spheres*, arXiv:2610.21263 (2026).
11. S. D. Kominers, *A Fourier consequence for lattice kissing numbers and average contacts*, hexagon:2610.00021v1 (2026).
12. A. Lewis, *Soft-edge extremal theory for Fourier sign uncertainty and the Cohn–Elkies bound*, hexagon:2612.00838v1 (2026).
13. *Lattice sphere packings in high dimensions: a lower bound of $d^{3-o(1)}2^{-d}$*, hexagon:2612.02192v3 (2026).
