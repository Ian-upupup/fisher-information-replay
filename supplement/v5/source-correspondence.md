# Reference correspondence: Nilsson, public edition 3, Section 2

Source: W. Nilsson, *Two limits of finite reports for Fisher information*, certxiv:2612.00146v3.
Versioned PDF: https://certxiv.org/pdf/certxiv:2612.00146v3.pdf
Bytes: 207784; SHA-256: 69544e11421da37ee78e96727e2dc455a08a00a42236d86ccb46f19d22a87721
Retrieval verified on 2026-12-29 UTC; the retained original PDF was independently extracted again for this check.

## Exact numerical correspondence (mathematical facts, not a copy of the article)

PDF page 2, Section 2 opening weight table, before Theorem 1:

| Character mask q (integer) | Original weight w_q | This article's weight w_q |
|---|---:|---:|
| 1 | 3 | 3 |
| 7 | 2 | 2 |
| 9 | 2 | 2 |
| 10 | 1 | 1 |
| 11 | 2 | 2 |
| 14 | 2 | 2 |

PDF page 3, first data table, immediately before the weighted-deficit argument:

| First three parity reports | Source trace triple | This article's direct fractional computation |
|---|---|---|
| (1,10,9) | (3,6,8) | (3,6,8) |
| (1,7,9) | (3,5,9) | (3,5,9) |
| (7,9,1) | (2,6,9) | (2,6,9) |

PDF page 3, last sentence of Section 2: the source leaves the joint nested-partition optimum without the final identification requirement unresolved.

## How to independently check the exact version

Download the versioned PDF above; compare its size and SHA-256. Inspect the weight table on PDF page 2 and the parity table at the top of PDF page 3. If pdftotext (Poppler) is available, use `pdftotext -f 2 -l 3 -layout nilsson.pdf -` to locate the numerical rows. Run the root verify.py separately to check the resulting traces from first principles. The independently computed scope is exactly the prescribed finite model, rather than a claim of priority over unverifiable earlier notes. The original PDF and authors' prose/code are not redistributed here; the numerical facts above are attributed to the original paper.
