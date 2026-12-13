# Twenty-Eight Illuminating Directions for Centrally Symmetric Convex Bodies in Dimension Four

**Qian Peng** (corresponding author, [qianpeng@student.unimelb.edu.au](mailto:qianpeng@student.unimelb.edu.au)) and **Peiwei Wu**  
December 13, 2026

[Manuscript source](main.tex) | [Exact verifier](verify_hadwiger_4d_sym28.py) | [Repository](https://github.com/zxcipo753/hadwiger-covering-4d-symmetric-28)

## Main result

Every centrally symmetric convex body in four dimensions can be illuminated by **14 pairs of opposite directions**. Thus $16 \le H_4^s \le 28$. The cube requires 16 directions. The conjectured upper bound of 16 remains open.

In symmetric John position, the 14 lines have two simultaneous properties.

- Open Euclidean cylinders of radius $999/1000$ about the lines cover the entire intersection of the slabs of a John decomposition with at most ten terms.
- For the 28 oriented unit vectors $d$, the sets $(4/5)d+(2499/2500)K$ cover $K$, including its interior.

The bound saves one opposite pair over [Xiang's 30 directions](https://doi.org/10.5281/zenodo.25138401) and two over [Prymak's 32 directions](https://hexagonmath.org/2612.00234v1). The proof chooses two contact bisectors and two tilted hexagons. The projections of the remaining contacts determine one rotation for the whole slab intersection. A second-moment inequality rules out a failure at the third line of a projective triple.

## Other results

- A common weak sign of the supporting normals on a fixed vector at each boundary point gives 16 directions. This includes a nontrivial segment summand. The paper also gives direct arguments for belt polytopes and zonoids.
- For the centred multiplicative Banach--Mazur distance, $d(K,B_2^4)^2 \le 8/(6-\sqrt{2})$ gives 16 directions and $d(K,B_2^4)^2 \le 2$ gives 24. Two rational planar octagons give the squared bound $116/67$ for 16 directions, with a rotation allowed at equality.
- Distances strictly below $2$, $3/2$ and $4/3$ from the cube, cross-polytope and regular 24-cell, respectively, give 16 directions. The paper gives matching distance witnesses for these fixed codes.
- If $rB_2^4 \subset K \subset B_\infty^4$ and $r^2>30726/34225$, a parity-dependent family of 16 directions suffices.
- The fixed-list obstructions concern a single list shared by all bodies compatible with the specified data. The paper also determines the illumination numbers of the model bodies and of Hansen polytopes on three graph vertices.

## Reproduce the exact computations

Use Python 3.8 or later from the repository root. The 879-line verifier uses only `itertools`, `math.isqrt` and `fractions.Fraction` from the standard library. All finite data are generated in memory. No packages, downloads or auxiliary input files are required.

```sh
python3 verify_hadwiger_4d_sym28.py
python3 -O verify_hadwiger_4d_sym28.py
python3 -OO verify_hadwiger_4d_sym28.py
PYTHONHASHSEED=42 python3 verify_hadwiger_4d_sym28.py
```

Each successful command writes exactly `PASS\n` to standard output and exits with status 0. The reported runs each took under one second and used less than 35 MiB. Timing and memory depend on the interpreter and hardware.

The certificate uses exact integers and rational numbers, including outward rounding by integer division and integer square roots. It has no floating-point operations, float or complex literals, true-division operators, `assert` statements or broad exception handlers. Each of 79 distinct semantic negative controls must be rejected with its specified error type and diagnostic. Optimization preserves these tests.

## What the program checks

| Computation | Count or maximum |
| --- | ---: |
| Enclosed integer-degree cosines | 91 |
| Closed parameter and angular cells | 67 x 30 = 2,010 |
| Simplex nodes, cutoff leaves, strict leaves, maximum depth | 91,778 / 1,618 / 67,718 / 15 |
| Edge occurrences, terminal intervals, maximum depth | 72,360 / 83,602 / 13 |
| Empty and retained scalar ranges | 1,731 / 279 |
| Distinct tail triples | 1,156 |
| Triple counts for angle bounds 1 through 8 | 299, 270, 219, 162, 107, 63, 30, 6 |
| Feasible positive and infeasible angular thresholds | 48 / 12 |
| Component and contact classes | 1,299 |
| Largest moment ratio at $(h_0,a)=(30,30)$ | 159913803/160000000 |
| Rational octagon rays per plane | 8 |
| Cube, axial and 24-cell vertex demands | 16 / 8 / 24 |
| Positive and negative parity chamber points | 19 / 13 |
| Maximum squared cube residual | 30726/34225 |
| 24-cell systems per side and vertices by side | 70 / 11 / 10 |
| Candidate steps per vertex and tight minima by side | 13 / 1 / 3 |
| Dual tests for the cross-polytope and the 24-cell | 16 each |
| Triple extensions, four-column tests and demand pairs | 16 / 3,360 / 780 |
| Labelled graphs and mixed cube projection vertices | 8 / 14 |
| Fixed-phase example | 10 contacts, 1 spike, 2 phases |
| Semantic negative controls | 79 |

The simplex subdivision and concave edge bisection provide two proofs of Finite Claim A on shared cell data. Claims B and C each have one implementation. The script also checks the scalar conditions for the common step, the polyhedral certificates and the indicated finite examples.

The manuscript proves the geometric reduction, the coverage of the continuous domains by the finite tests, and the phase selection argument. For the graph family the program checks stable sets and the relevant product and square descriptions. Product and bipyramid arguments in the paper imply the illumination numbers. The computation is an exact arithmetic certificate. It does not sample real bodies or constitute a proof-assistant formalization.

## Citation

Please cite Qian Peng and Peiwei Wu, *Twenty-Eight Illuminating Directions for Centrally Symmetric Convex Bodies in Dimension Four* (2026). [Citation metadata](CITATION.cff) gives the preferred citation and the authors' identifiers.
