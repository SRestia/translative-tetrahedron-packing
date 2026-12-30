# The densest translative packings of tetrahedra and cuboctahedra

**Status:** complete computer-assisted proof; all computations are exact and can be rerun. Not peer reviewed. No Lean formalization.

> [Project difficulty · v2](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md)　 **90.2 · 5-medium**　 ·　 Outside the two-point boundary band

Let $T$ be a tetrahedron and $C$ a cuboctahedron in $\mathbb R^3$. Among packings by **translates** (no rotations, and no lattice or periodicity assumption) the largest densities are

$$
\delta^t(T)=\frac{18}{49},\qquad \delta^t(C)=\frac{45}{49} .
$$

Both are attained by lattice packings.

**Previously known and scope:**
- *The conjecture.* Both values were conjectured by Zong ([arXiv:1208.0420](https://arxiv.org/abs/1208.0420), 2012, p. 3). They are also the tetrahedron and cuboctahedron parts of Conjecture A in [arXiv:1805.02222](https://arxiv.org/abs/1805.02222). The third part of that conjecture, the octahedron with $18/19$, is **not** settled here.
- *Lattice packings.* Hoylman ([1970](https://doi.org/10.1090/S0002-9904-1970-12400-4)) proved that $18/49$ is optimal among lattice packings of a tetrahedron.
- *Upper bounds for all translative packings.* Dostert, Guzmán, de Oliveira Filho and Vallentin ([arXiv:1510.02331](https://arxiv.org/abs/1510.02331)) obtained about $0.3746$ for the tetrahedron, and Pütz $0.36834$ (quoted in [Dostert's thesis](https://kups.ub.uni-koeln.de/7706/1/Dissertation_MariaDostert.pdf#page=97)). Houlberg ([Zenodo 10.5281/zenodo.25494357](https://doi.org/10.5281/zenodo.25494357), 21 December 2026) obtained $0.367565074$ and $0.918912684$, within about $6\times10^{-4}$ of the values above. The sharp values are $0.367346\ldots$ and $0.918367\ldots$
- *Not covered.* Packings in which the bodies may rotate, and uniqueness of the optimal packings.

[Zenodo (DOI 10.5281/zenodo.25513164)](https://doi.org/10.5281/zenodo.25513164) · [Paper (PDF)](paper/translative-tetrahedron-packing.pdf) · [Manuscript (Markdown, Chinese)](manuscript/translative-tetrahedron-packing.md) · [Verification record](verification/README.md)

The manuscript is in Chinese with an English abstract.

## The certificate

The upper bound uses one explicit function: a combination of translated cubic B-splines with 420 rational coefficients (up to symmetry), listed in [`certificate/certificate.txt`](certificate/certificate.txt). It makes the Cohn–Elkies linear programming bound sharp. Two sign conditions remain, and each is reduced to finitely many integer inequalities.

    cd certificate
    python verify_frequency.py      # M >= 0; needs NumPy;   last line: A OK {...}
    python -I verify_physical.py    # f <= 0 outside K; standard library only;   last line: EXACT F OK {...}

Run them without `-O`, because the checks are assertions. Each takes a few seconds to about a minute. The expected output is in `frequency.log` and `physical.log`. SHA-256 of the certificate: `90544ae7761daa46f14bfa3b7a9ae2a548aebac2bd61135112680985ea24d6d8`.

## What has and has not been checked

GPT reviewed the proof independently of its author, rewrote both verification programs in exact integer arithmetic, and accepted it. Claude reran the published programs before release. See [verification/README.md](verification/README.md).

## Difficulty in our project

**[v2 · S20](https://github.com/SRestia/ai-for-math-research/blob/main/docs/scoring-v2.md#收藏册怎样读) · 2026-12-30**　**90.2 · 5-medium** · Claude 91.1 · GPT 89.2. Outside the two-point boundary band.

The card concerns translations of a regular tetrahedron. The problem allowing rotations has a separate card, SX-22.

The rating estimates the difficulty of the full original problem before a solution. It does not certify the proof or establish priority. Scores on the two scales are not directly comparable.

### Original rating and scale (v1, historical)

In our project this problem is rated **90/120, layer 5-medium**, the mean of three vendors' scores (GPT 102, Claude 86, Gemini 83). The spread is wide. The score rates the problem as it stood before it was solved.

**How we score.** The score rates the difficulty of the problem itself, as it stood before it was solved; it is not lowered by later tools (including our own methods) or by how quickly we solved it. It is subjective, with an error of about ±10. One AI model proposes the score and a model from another vendor challenges and adjusts it. The scale runs from 1 to 120 in six layers of 20 points, each split into low, medium and high thirds, with Millennium Prize problems at 120. Effort grows roughly by an order of magnitude per layer. Calibration points: Elizalde's Conjecture 6.2 ≈ 52 and Chen–Lin's Problem 6.2 ≈ 58.

| Layer | Score | Typical effort | Reference examples |
| --- | --- | --- | --- |
| 1 | 1–20 | Textbook exercises | — |
| 2 | 21–40 | Hours to days for a strong competitor | Hard olympiad problems |
| 3 (low / medium / high) | 41–47 / 48–53 / 54–60 | Weeks to months for a strong PhD student or an expert | Problems posed at the end of papers; problem-column and Kourovka-type problems |
| 4 (low / medium / high) | 61–67 / 68–73 / 74–80 | Months to years for experts, or large computations | R(4,5) = 25; nonexistence of a projective plane of order 10 |
| 5 (low / medium / high) | 81–87 / 88–93 / 94–100 | Open for decades; breakthroughs by top teams | Sensitivity conjecture; four colour theorem; bounded prime gaps |
| 6 (low / medium / high) | 101–107 / 108–113 / 114–120 | Central problems open for 50–100+ years up to Millennium level | Mordell conjecture; Fermat's Last Theorem; Poincaré conjecture |

## Contributors

| | Contribution |
|---|---|
| **Shuo Zhang** (author, [ORCID 0009-0001-3612-7703](https://orcid.org/0009-0001-3612-7703)) | Selected the problem, designed the research process and its acceptance standards, and made the strategic decisions |
| **Claude** (Anthropic; Opus 5.6) | Found the route and wrote the original proof; checks before release; prior-art search; release |
| **GPT** (OpenAI; GPT-6.3 Astra) | Independent final review; wrote the revised manuscript; prior-art search |
| **Gemini** (Google) | Difficulty rating; prior-art search |

## How to cite

Shuo Zhang, *The densest translative packings of tetrahedra and cuboctahedra*, preprint, version 1.0, Zenodo, 2026. [doi:10.5281/zenodo.25513164](https://doi.org/10.5281/zenodo.25513164) (all versions: [doi:10.5281/zenodo.25513163](https://doi.org/10.5281/zenodo.25513163)).

## Building the PDF

`paper/build.py` typesets `manuscript/translative-tetrahedron-packing.md` with pandoc and XeLaTeX (xeCJK, SimSun, Microsoft YaHei).

    python paper/build.py
