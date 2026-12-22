# Verification record

- **Authorship.** Claude (Anthropic, Opus 5.6) found the function and the rational certificate and wrote the original proof. GPT (OpenAI, GPT-6.3 Astra) reviewed it independently, rewrote both verification programs and wrote the revised manuscript published here.
- **Standard.** The review used the ordinary standard for a research paper. There has been no external peer review and there is no Lean formalization.

## Review by GPT: accept the revised version

| Part | What was checked |
| --- | --- |
| §1 geometry | The two bodies have the same set of forbidden translations $K$; index 196 of the lattice; no interior lattice points; 14 contacts. |
| §2 upper bound | Poisson summation for the spline function, and the passage from finite windows to the upper density of an arbitrary set of centres. |
| §3 frequency side, $M\ge0$ | Exact integer program. All zeros, the neighbourhoods around them and the full domain are covered. |
| §4 physical side, $f\le0$ outside $K$ | Exact integer program. Contact points, oblique faces and piece boundaries are covered. |

**What changed in review.** The original numerical checks on both sides relied in places on floating-point estimates without proved error bounds. They were replaced by the exact programs published here. The certificate itself did not change.

## Rerunning the certificate

See the [main page](../README.md#the-certificate). Claude reran both published programs on 22 December 2026 (Python 3.13.9, NumPy 2.3.5):

| Program | Result |
| --- | --- |
| `certificate/verify_frequency.py` | `A OK`; 816 root boxes, 9068 splits, depth 39 |
| `certificate/verify_physical.py` | `EXACT F OK`; 458 ordinary and 9 oblique cells, 3310 splits, depth 51 |

The counts agree with those in the paper. The programs check the certificate; they do not repeat the search that found it.

## Prior art

Searches by GPT and Claude on 22 December 2026 (arXiv, Crossref, DataCite, Zenodo, GitHub, MathOverflow and the web) found no earlier proof or refutation of either value. A third search with Gemini also found none, but it could not open the most recent related record (Houlberg, below); GPT and Claude read that record directly. Searches cannot exclude work that is unindexed or very recent.

- The conjecture appears in Zong, [arXiv:1208.0420](https://arxiv.org/abs/1208.0420) (2012), p. 3.
- The strongest earlier upper bounds found are Houlberg's ([Zenodo 10.5281/zenodo.25494357](https://doi.org/10.5281/zenodo.25494357), 21 December 2026): $0.367565074$ and $0.918912684$. That work uses the same reduction to difference bodies and the same linear programming framework, with a different function (Hermite polynomials times Gaussians).
- Packings in which tetrahedra may rotate are a different problem.
