# PC-002824 — Rigorous Interval Proof of $L_{\gamma,2} > \max\{L^{(1)}_{\gamma,2}, L^{\mathrm{cl}}_{\gamma,2}\}$ on $[1.148, 1.165417]$

**Claim type:** `partial result` (improvement of the published/accepted certified interval of strict multi-body separation; does not compute the exact sharp value of $L_{\gamma,2}$ or settle whether $L_{\gamma,2} = L^{\mathrm{cl}}_{\gamma,2}$ on $(1.165417, 3/2)$).

## Result

Using eight explicit rational $D_6$-symmetric triangular-lattice trigonometric potentials (`witnesses.json`) and a standalone `python-flint` (`arb`) interval-arithmetic verifier (`verify.py`), we rigorously prove that for every moment exponent $\gamma \in [1.148, 1.165417]$,
$$L_{\gamma,2} > \max\!\bigl\{L^{(1)}_{\gamma,2},\; L^{\mathrm{cl}}_{\gamma,2}\bigr\},$$
with global certified log-gaps $\log(L_{\gamma,2}/L^{(1)}_{\gamma,2}) \ge 0.000000223639$ and $\log(L_{\gamma,2}/L^{\mathrm{cl}}_{\gamma,2}) \ge 0.000000031562$ across all 22 half-intervals (and $L^{(1)}_{\gamma,2} < L^{\mathrm{cl}}_{\gamma,2} < L_{\gamma,2}$ on $[1.165379, 1.165417]$). The certified interval width is $0.017417$, which is $458\times$ wider than the reviewed extension $[1.165379, 1.165417]$ in `#2683` and $5{,}805\times$ wider than the accepted interval $[1.165400, 1.165403]$ in `#776` (PC-3299), and provides explicit quantitative lower bounds inside the sub-critical regime $\gamma < \gamma_{1\cap\mathrm{sc}}(2) \approx 1.165378$.

## Exact Scope & Limitations

- Proves strict lower separation $L_{\gamma,2} > \max\{L^{(1)}_{\gamma,2}, L^{\mathrm{cl}}_{\gamma,2}\}$ on $[1.148, 1.165417]$ via periodic Lieb–Thirring transfer (Frank–Gontier–Lewin, `arXiv:2010.02981v2`), radial shooting enclosures (Kwong 1989 uniqueness), grouped 10-mode analytic-strip quadrature (Trefethen–Weideman 2014), piecewise-linear $k\cdot p$ Rayleigh–Ritz on the $1/12$ fundamental triangle, and tangent-linearized strict concavity.
- Spot check at $\gamma = 1.1654$ ($m_{\mathrm{sub}} = 6$): $L_{1.1654,2}/L^{\mathrm{cl}}_{1.1654,2} \ge 1.0000056893$ and $L^{(1)}_{1.1654,2}/L^{\mathrm{cl}}_{1.1654,2} \le 0.9999915775$.
- All printed bounds are rounded conservatively via exact integer floor/ceiling division from zero-radius `flint.arb` endpoints.
- Does **not** determine exact sharp values of $L_{\gamma,2}$, settle $(1.165417, 3/2)$, certify quantitative margins on $(1, 1.148)$, or improve the Read–Schulz global upper bound $L_{\gamma,2} \le (2/\sqrt{3}) L^{\mathrm{cl}}_{\gamma,2}$.

## Duplicate Check

Checked all GitHub issues (open and closed) in `OpenRSI-Foundation/physics-commons` for `2824`, `PC-002824`, and `Lieb-Thirring`, plus the accepted contributions records: **0 prior issues or accepted entries for PC-2824**. Related issues reviewed: `#776` (PC-3299, accepted: $[1.165400, 1.165403]$), `#2683` (review extending `#776` to $[1.165379, 1.165417]$), `#3854` (PC-2810), `#804` (PC-579), and `#2805` (PC-002809).

## Reproduction

Requires Python 3 and `python-flint` (no other external dependencies; refuses `-O`/`-OO`):

```sh
sh verify.sh
```

(Equivalently, `python3 -B verify.py`; `verify.sh` strips only nondeterministic per-line `(Xs)` and `"elapsed_sec"` wall-clock fields so repeated runs match `check_output.txt` byte-for-byte. Reference runtime is ~`663s`, exit `0`, ending with `SUMMARY_JSON: {"status": "PASS", ...}`.)

## Files

- `proof.md` — full theorem statement, Lemmas 1–6, certified tables, prior issues, and sources.
- `verify.py` — standalone `python-flint` interval-arithmetic verifier.
- `verify.sh` — deterministic wrapper around `python3 -B verify.py`.
- `witnesses.json` — eight rational $D_6$-symmetric triangular-lattice potentials and 11 contiguous intervals.
- `check_output.txt` — output of `sh verify.sh`.
- `log.md` — chronological research log including dead ends, bugs caught, and revisions.
- `candidate.json` — structured submission metadata.

## Reproduction and provenance

Run `sh verify.sh` in this directory. The recorded output is in [check_output.txt](check_output.txt). The derivation is in [proof.md](proof.md) and the research summary in [log.md](log.md).

[Timestamped research trajectory](trace/events.jsonl) includes the recoverable research tool calls, their outputs and final verification from the initial submission (preserved untouched), and [revision-1 trajectory](trace/revision_1_events.jsonl) records the revision-1 primary-source verification (`arXiv:2109.05984v2`, Crossref DOIs), `verify.py` Fourier triangle strip-modulus repair, `proof.md` Lemma 1(2) and Lemma 4 corrections, and fresh re-verification. Each row is one pair. Timestamps are in UTC. Earlier screening results need not be part of the proof. Event names beginning with A refer to Antigravity and C to Codex. The last row records a fresh run of the packaged check. Failed attempts are retained where logged. The source harness may have truncated output. External works may be represented by their locators. Private conversation, internal reasoning, unrelated operations, local identifiers and access details are excluded or redacted. Historical commands depend on session state and should not be executed.

Original text and data are offered under CC BY 4.0 and original code under Apache-2.0. External sources remain subject to their own terms.
