# z(14,20;3,3) = 131

[![DOI](https://zenodo.org/badge/DOI/10.5281/zenodo.25651439.svg)](https://doi.org/10.5281/zenodo.25651439)

This repository contains a computer-assisted proof that no 14×20 matrix of 0s and 1s with 132 ones is free of 3×3 all-ones submatrices. So z(14,20;3,3) ≤ 131. Matrices with 131 ones were already known, so **z(14,20;3,3) = 131**.

**Status.** Two complete searches found no matrix with 132 ones. They share some code. A third program, which shares no code with them, has so far been run on a random sample only. The proof also uses upper bounds by other authors. No independent person has reviewed it yet. See [What is not claimed](#what-is-not-claimed).

## Definition

z(14,20;3,3) is the largest number of 1s in a 14×20 matrix of 0s and 1s with no 3×3 all-ones submatrix. The 3 rows and 3 columns of the submatrix can be any rows and columns. They don't have to be next to each other.

## Prior bounds

- **Lower bound 131.** The first matrix that we know of is by B. Borsik, [Z14_20_3_3_131.txt](https://github.com/balazsborsik/Zarankiewicz/blob/main/output/K33/graphs/Z14_20_3_3_131.txt), published in October 2025 with his BSc thesis. Different matrices were found later by A. Norris, [Zenodo 22985558](https://doi.org/10.5281/zenodo.22985558) (27 September 2026), and J. Amaro, [joaoamaro70/zarankiewicz](https://github.com/joaoamaro70/zarankiewicz) (24 October 2026). The matrix of Norris is copied in [grids/](grids/) under its license, CC BY 4.0. **The lower bound is not our result.** (Corrected on 26 December 2026: version 1.0.0 did not mention Borsik.)
- **Upper bound 134** is from [joaoamaro70/zarankiewicz](https://github.com/joaoamaro70/zarankiewicz), and **133** is from our [earlier record](https://doi.org/10.5281/zenodo.25520098).

## How the proof works

A matrix with more than 131 ones can be reduced to exactly 132 by deleting ones. In such a matrix every row has at least 7 ones, because z(13,20) ≤ 125, and every column has at least 4, because z(14,19) ≤ 128.

1. **Beginnings.** The 5 heaviest rows of such a matrix form one of 5,215,764 starting shapes, up to reordering rows and columns.
2. **Searches.** For each starting shape, the programs show that the other 9 rows cannot be added.

The full argument is in [PROOF.md](PROOF.md).

## The runs

| | search 1 | search 2 | search 3 |
|---|---|---|---|
| method | combined: one step of search 2, then branch and bound | row by row | rows in order of cost |
| source | [hybrid.py](src/speed/hybrid.py), [bnb.c](src/speed/bnb.c), [fast.c](src/speed/fast.c) | [fast.c](src/speed/fast.c) | [indep.cpp](src/indep/indep.cpp) |
| starting shapes done | 5,215,764 (all) | 5,215,764 (all) | 1,000 (random sample) |
| matrices with 132 ones found | **0** | **0** | **0** |
| CPU time | 2,202 core-hours | 3,028 core-hours | 0.75 core-hours |

Searches 1 and 2 ran on the Hummingbird cluster of UC Santa Cruz (24-core nodes, 72 cores in all) on 22–25 December 2026. Search 3 ran on a laptop.

**The list of starting shapes** was checked with separate programs. All possible beginnings were built by another method: 11,961,341. All shapes of the list are among them, and each of the other 6,745,577 was proved, in whole numbers, not to be the beginning of a matrix with 132 ones.

## Consequences

Deleting a lightest row or column gives new upper bounds for larger sizes. For example, a 15×20 matrix with 141 ones has a row with at most ⌊141/15⌋ = 9 ones, and deleting it leaves at least 132 ones in 14×20.

| size | lower bound | previous upper bound | new upper bound | from |
|---|---|---|---|---|
| 14×21 | 136 | 139 [1] | **137** | 14×20 |
| 14×22 | 142 | 145 [1] | **143** | 14×21 |
| 14×23 | 146 | 151 [2] | **149** | 14×22 |
| 15×20 | 139 | 142 [3] | **140** | 14×20 |
| 15×21 | 144 | 148 [1] | **146** | 14×21 |
| 15×22 | 150 | 155 [2] | **152** | 15×21 |
| 15×23 | 156 | 160 [2] | **158** | 15×22 |
| 16×20 | 147 | 150 [4] | **149** | 15×20 |
| 16×21 | 152 | 157 [4] | **155** | 15×21 |
| 16×22 | 158 | 163 [2] | **162** | 15×22 |

The lower bounds are by [B. Borsik](https://github.com/balazsborsik/Zarankiewicz) (2025); most were found again later, see the table of [joaoamaro70](https://github.com/joaoamaro70/zarankiewicz). Previous upper bounds: [1] our [earlier record](https://doi.org/10.5281/zenodo.25520098); [2] C. D. Montilva Guillen, https://doi.org/10.5281/zenodo.24692101; [3] S. Iordanis, https://doi.org/10.5281/zenodo.25012034; [4] by the same deletion from z(16,19) ≤ 143, J. Wei, https://doi.org/10.5281/zenodo.24553293. `verify_data.py` checks the arithmetic of the new bounds.

## What the result depends on

| input | source |
|---|---|
| z(14,19) ≤ 128 | S. Iordanis, https://doi.org/10.5281/zenodo.24514126; second proof by K. Choi, https://doi.org/10.5281/zenodo.24666330 |
| z(13,20) ≤ 125 | [joaoamaro70](https://github.com/joaoamaro70/zarankiewicz); re-proved in our [earlier record](https://doi.org/10.5281/zenodo.25520098) from z(13,19) ≤ 120 and z(12,20) ≤ 120 |
| z(13,19) ≤ 120 | S. Iordanis, same record; also O. Fedorenko, https://doi.org/10.5281/zenodo.23637633 |
| z(12,20) ≤ 120 | K. Afrasyab, [arXiv:2608.08154](https://arxiv.org/abs/2608.08154); it also follows from z(12,18) ≤ 108, S. Hou, [arXiv:2608.08549](https://arxiv.org/abs/2608.08549) |

As far as we know, these inputs are preprints or deposits, not peer reviewed. For z(14,19) ≤ 128, S. Iordanis states that the proof files of that record were checked only with a version of `lrat-check` that has a known flaw, and have not been checked again with a strict checker. The proof by K. Choi was checked with a strict checker. A complete run of search 3 would remove this input.

## How to check it

To check that the records are complete and add up to the numbers above (Python 3 only, about a minute):

```
python verify_data.py
```

To build the programs, run the tests, and repeat the check of the starting shapes (gcc and g++, and a processor with AVX2):

```
python build.py
python check.py
python startcheck.py --jobs 4
```

To repeat any part of a search, here part 7 of 5,000 of search 2:

```
python search.py 2 7 5000
```

All parts together repeat the whole search. The programs were used on Windows. Searches 1 and 2 were also built and run on Linux.

## Tests of the programs

`check.py` runs these tests:

- The program that builds the starting shapes gives the same shapes as a plain brute force on 3 small sizes.
- Searches 2 and 3 find the same kinds of matrices as the program of our earlier record on 10 small cases. These include the known values z(8,9) = 45 and z(10,11) = 64.
- Search 3 finds the 131-one matrix of Norris again from its 7 heaviest rows.
- 2,238 checks on beginnings of matrices with 128 and 130 ones: none was wrongly ruled out.
- The whole-number proofs give the same verdict as a plain check over all 2^20 rows on 50 shapes.

## What is not claimed

- **No fully independent confirmation yet.** Searches 1 and 2 share [fast.c](src/speed/fast.c). An error there could affect both. Search 3 is separate, but a sample is evidence, not a proof. A complete run of search 3 is planned.
- **No certificate.** No machine-checkable certificate is produced. The proof relies on the programs being correct.
- **Not reviewed.** No independent person has reviewed the proof yet.
- **A conflicting claim.** [J. Padhi](https://papers.ssrn.com/sol3/papers.cfm?abstract_id=6960039) (SSRN, June 2026) gives z(14,20;3,3) = 124. The matrices with 131 ones show that this value is too small.

## Use of AI tools

This project used generative AI. The author directed Claude (Anthropic), used through the Claude Code tool. It wrote the programs and the text, and ran the computations on the laptop. The author ran the cluster jobs and takes full responsibility for the content.

## Credit

Row-by-row orderly generation for this problem is by J. Amaro ([joaoamaro70/zarankiewicz](https://github.com/joaoamaro70/zarankiewicz), `approaches/orderly`), following McKay's canonical augmentation. No code of theirs is used.

## Sources checked

Checked on 26 December 2026. No upper bound below 133 and no exact value for 14×20 was found, apart from the claim by Padhi above: recent Zenodo and arXiv records, a GitHub search, the tables and issues of joaoamaro70, jasondavies, iscottyd, pinetail-a and P-Srikanthan, and a web search.
