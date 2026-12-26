# PC-5082: A Smooth Hyperbolic Attractor without Box Dimension

**Author:** Bo Chen (University of Hong Kong)

Complete resolution of OpenPhysics Commons problem **PC-5082** (negative answer to the attracting case of Jurga, Question 5.2, [arXiv:2102.04375](https://arxiv.org/abs/2102.04375)).

## Main Result

There exists a $C^\infty$ diffeomorphism $f: S^{16} \to S^{16}$ with an open trapping region $U$ ($f(\overline{U}) \subset U$) such that the compact transitive uniformly hyperbolic attractor $\Lambda = \bigcap_{n\ge 0} f^n(\overline{U})$ (with one-dimensional unstable bundle) does not have a box dimension:
$$\underline{\dim}_B \Lambda < 3.30 < 3.45 < \overline{\dim}_B \Lambda.$$

## Repository Contents

- `paper.pdf` / `paper/main.pdf` / `paper.tex` — Compiled manuscript and LaTeX source.
- `PROOF.md` — Full proof in Markdown (Sections 1--6).
- `check_5082.py` — Pure standard-library Python exact quadratic-field verification of the 17-letter word seam identities (286,093 prefixes and 17 terminal seams), Liouville approximant separation and off-resonance overlap controls, and the $Q = 2^{128}$ numerical dimension margins.
- `check_output.txt` — Recorded output of `python3 check_5082.py`.
- `AI_TRAJECTORY.md` & `trace/session_trace.jsonl` — Sanitized AI-assisted derivation and independent-review trajectory (34 events).
- `CITATION.cff` & `SHA256SUMS` — Citation metadata and file checksums.
