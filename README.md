# PC-11293: Effective All-Dimensional Cohn–Elkies Bounds and Exact Poisson–Mellin-Strip Lower Bounds

Partial result for **PC-11293** (*Exponential decay rate of the unrestricted sphere-packing density*).

## Summary

For $a_d := -\log_2(\Delta_d)/d$ and $\alpha_* := \frac{1}{2}\log_2(2\pi/e) = 0.6044005442916777\ldots$:

1. **Theorem 1 (explicit all-dimensional upper bounds on $\Delta_d$):** Using a completely explicit two-shell Mellin–Fourier Cohn–Elkies pair $(f_-, f_+)$ with exact damping ratio $b(a) = (1-\gamma)e^{-\delta_U a}\cosh a/\cosh(Ua)$, uniform positive-shell transition bounds, and a finite Newton forward-difference + Cauchy bound for positivity on $[0, r_*]$:
   - $a_d \ge a_d^{\mathrm{LP}} > 0.5997926 > \alpha_{\mathrm{KL}} = 0.5990557668\ldots$ for every integer $d \ge 2 \times 10^{14}$,
   - $a_d \ge a_d^{\mathrm{LP}} > 0.6006405 > 0.600$ for every integer $d \ge 3 \times 10^{14}$,
   - $\Delta_d \le \mathrm{LP}_d \le (\pi d)^{-1/2}(e/(2\pi))^{d/2}\exp(2.074\,d^{3/4})$ and $a_d \ge a_d^{\mathrm{LP}} \ge \alpha_* - 3.0\,d^{-1/4}$ for every integer $d \ge 2 \times 10^{26}$.
2. **Theorem 2 (exact closed-form Poisson–Mellin-strip functional and explicit lower bounds on $\mathrm{LP}_d, A_\pm(d)$):** Exact closed forms for $\widehat{p_\sigma}(t)$, $I_\sigma(x)$, $J_{1-\eta}$, $E_{1-\eta}(0)$, and $G(a) = \ln((\pi|a|/2)/\tanh(\pi|a|/2))$, exact positive-definite Binet decomposition ($B_\lambda(y) > 0$ for all $\lambda > 0, y \in \mathbb{R}$), sharp strip optimum $c_0^{\mathrm{opt}} = 0.05873821573\ldots$, and:
   - $r_{\mathrm{CE}}(d) \ge A_-(d) > A_+(d) > \sqrt{d}/\pi$ for every integer $d \ge 110$,
   - $r_{\mathrm{CE}}(d) \ge A_-(d) > A_+(d) \ge \sqrt{d}/\pi + 0.050\,d^{-1/6}$ (hence $a_d^{\mathrm{LP}} \le \alpha_* - 0.226\,d^{-2/3} + \frac{\log_2(\pi d)}{2d}$) for every $d \ge 50{,}000$,
   - $r_{\mathrm{CE}}(d) \ge A_-(d) > A_+(d) \ge \sqrt{d}/\pi + 0.055\,d^{-1/6}$ (hence $a_d^{\mathrm{LP}} \le \alpha_* - 0.249\,d^{-2/3} + \frac{\log_2(\pi d)}{2d}$) for every $d \ge 1{,}000{,}000$.

The main open question of PC-11293 (convergence of $a_d$ and closing $[\alpha_*, 1]$) remains open. This submission does not overlap `PC-11296` ($d=10$), `PC-11958` (three-point SDP $S_d$), or `PC-12585` (spherical Delsarte rate $F_{\mathrm{S}}(s)$).

## Files

- `proof.md` — full self-contained proofs of Theorems 1 and 2, with prior-work attribution and scope statement.
- `verify.py` — `flint.arb` (`ctx.dps = 80`) certificate verifier checking every constant, sub-regime inequality, monotonicity condition, and block enclosure.
- `verify.sh` — runs `verify.py`, writes `check_output.txt`, and prints it.
- `check_output.txt` — captured output of `sh verify.sh`.
- `log.md` — concise research log.

## Reproduction

Requires Python 3 with `python-flint` (`flint.arb`). Run:

```sh
sh verify.sh
```

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification from the initial submission (preserved untouched), and [revision-1 trajectory](trace/revision_1_events.jsonl) records the revision-1 mathematical corrections, interval recertification, and re-verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
