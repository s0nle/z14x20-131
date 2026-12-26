# Why the computation proves z(14,20;3,3) ≤ 131

This file explains why, if the programs are correct and the runs are complete, no 14×20 grid with 132 ones exists.

A **grid** is a matrix of 0s and 1s. It is **K33-free** if no three rows have three common columns. The **weight** of a row or column is its number of ones. A **shape** is a K33-free grid up to reordering its rows and its columns. C(x,j) is the binomial coefficient, 0 if x < j.

## 1. Reduction

Suppose a 14×20 K33-free grid has more than 131 ones. Deleting ones keeps it K33-free, so there is one, X, with exactly 132.

- **Rows.** If a row had weight at most 6, deleting it would leave a 13×20 K33-free grid with at least 126 ones. This contradicts z(13,20) ≤ 125. So every row has weight at least 7.
- **Columns.** If a column had weight at most 3, deleting it would leave a 14×19 K33-free grid with at least 129 ones. This contradicts z(14,19) ≤ 128. So every column has weight at least 4.

Call a 14×20 K33-free grid with 132 ones, rows ≥ 7 and columns ≥ 4 **valid**. We show that there is no valid grid.

## 2. Beginnings

Order the rows of a valid grid X by weight, heaviest first, ties in any order. The first 5 rows form a **beginning** of X. Let e be its number of ones and w the least weight among its rows. The other 9 rows have weight at least 7 and at most w, so

  w ≥ 7,  e + 9w ≥ 132,  e + 63 ≤ 132.  (1)

The searches start from a fixed list of 5,215,764 shapes with 5 rows, `data/start_shapes.s5.gz`. Section 3 shows that **every beginning of every valid grid is on this list**. Section 4 shows that no shape on the list leads to a valid grid.

## 3. The list is complete

The list was made by `src/speed/fast.c`. The check below uses other programs and another method (`startcheck.py`).

**Step 1: all candidates.** A 5-row grid is determined, up to column order, by how many columns it has of each of the 32 types (which of the 5 rows have a one there). It is K33-free exactly when, for every three rows, at most 2 columns contain all three. `shapes5.cpp` lists all such counts that sum to 20 and satisfy (1), one for each class under the 120 row orders:

- *heavy part*: the 16 types with 3 or more ones. Each count is at most 2. One representative of each class is kept, the one with the smallest key.
- *light part*: the 16 types with at most 2 ones. For each heavy part, all light parts are tried, and one is kept for each class under the row orders that fix the heavy part.

The result is 11,961,341 shapes. All 5,215,764 shapes of the list are among them. The other 6,745,577 are not on the list.

**Step 2: the others are impossible.** Let Q be a K33-free grid with k rows, and suppose s = 14−k rows with R ones in total are to be added. Let x stand for an added row (a set of columns). Take any whole numbers y(t) ≥ 0, one for each set t of three columns. Let c(t) be the number of rows of Q that contain t. In a completion, at most 2−c(t) added rows contain t. Write y(x) for the sum of y(t) over the t inside x. Then

  Σ y(x) ≤ A, where A = Σ y(t)·(2−c(t)).

Fix a whole number K > 0 and put v(x) = K·|x| − y(x). Then Σ v(x) ≥ K·R − A. Let λ be the largest v(x) over all rows x that may be added: weight between 7 and the least weight in Q, and at most 2 ones in common with any two rows of Q. (A weight above R − 7(s−1) is also impossible.) So:

- **Rule 1.** If s·λ < K·R − A, then Q has no completion.
- **Rule 2.** If (s−1)·λ + v(r) < K·R − A, then Q has no completion that uses the row r. So no valid grid has Q+r as a beginning.

`prove5.cpp` applies this to each missing shape Y. Remove one row r of least weight from Y and let Q be the other 4 rows. All other rows of a valid grid with beginning Y have weight at most that of r, so they are allowed in the definition of λ. Rule 1 or rule 2 for Q, or rule 1 for Y itself, proves that Y is not a beginning of a valid grid. The runs proved this for all 6,745,577 shapes.

The numbers y come from a floating-point linear program (`hint.c`, which uses `src/speed/score.h`). They are not trusted. The rules hold for every y ≥ 0, and `prove5.cpp` computes A, λ and v in whole numbers itself. Bad numbers can only make a proof fail.

This check does not use the column minimum.

## 4. No shape on the list leads to a valid grid

Searches 1 and 2 show that no shape on the list is the canonical beginning (see search 2 below) of a valid grid. That is enough, because the canonical beginning of a valid grid is on the list. They do not show that a shape has no completion at all: a completion may be skipped if it is found from another shape. Search 3 looks for all completions of a shape.

Three programs search below the shapes. Searches 1 and 2 are complete. Search 3 has so far been run on a random sample only.

### Search 2: row by row (`src/speed/fast.c`)

This is a faster version of program 1 of our [earlier record](https://doi.org/10.5281/zenodo.25520098), whose PROOF.md gives the argument for the row order, the identical columns, the candidate lists and the counting rules. In short: from a valid grid, remove again and again a row of least weight with the largest key. The key depends only on the shape. The program adds a row only if it is such a removable row, and keeps all ties. So it passes through a copy of every one of these partial grids. The one with 5 rows, the *canonical beginning* of the grid, is a beginning, so it is on the list. New in this version:

- **Weights.** For each starting shape, numbers y as in section 3 are computed. Rule 1 rejects the shape. Otherwise put cost(x) = λ − v(x) ≥ 0. The costs of the added rows sum to at most B = sλ − (K·R − A). A row is tried only if its cost fits in what is left of B.
- **Counting rules only for early rows.** They are skipped from 7 rows on. Leaving out a rule cannot lose a grid.
- **Heavy rows first.** If s rows with R ones are still to come, some of them must have at least ⌈R/s⌉ ones, and a count gives a least number q of such rows. A row can be repeated at most twice, because three equal rows with 3 or more ones are not K33-free. So if fewer than q/2 different rows of that weight still fit, the partial grid is dropped. The rest of the list is only computed when needed.

### Search 1: combined (`src/speed/hybrid.py`)

1. `fast.c` looks for one more row. If no removable sixth row passes its rules, the shape is finished.
2. Otherwise `bnb.c` searches. At each step it applies rule 1 to the rows that may still come. If that does not reject, it picks a row r and searches all completions that use r. Then it deletes r, and all rows that become r by exchanging columns that are identical in the rows placed so far, and repeats. The deletion is correct: such an exchange turns a completion that uses one of those rows into a completion that uses r, and these have been searched.
3. Shapes that take more than 60 seconds are split into all their removable 6-row children by `fast.c`, and the children go back to step 1. The same is done at 6 rows. From 7 rows on there is no time limit.

### Search 3: separate program (`src/indep/indep.cpp`)

It shares no code with the others. It adds rows in order of cost, not weight, and has no removable-row test.

At a partial grid with s rows and R ones to come, let L be the set of rows that may still come. Columns with equal entries in all placed rows form a *class*. The numbers y are equal on column triples with the same classes. So cost(x) depends only on the *type* of x, the number of ones it has in each class.

- **Order.** Order the added rows by (cost, type). The first has cost c with s·c ≤ B. The others come at the same place or later, and cost at most B − c − (s−2)c each.
- **Identical columns.** Permuting columns inside the classes changes neither the placed rows nor the costs and types. So the next row may be assumed to have its ones in the first columns of each class.
- **New numbers.** At any partial grid new numbers y may be computed for its own set L and its own classes. The restriction from the earlier order is already part of L, and L stays the same when columns are permuted inside the classes. So the ordering can start again.

It uses the column minimum only to accept or refuse a finished grid. A complete run could therefore drop the bound z(14,19) ≤ 128.

## 5. What this argument does not cover

- It is about the methods. It does not prove that the programs do exactly what is described.
- It takes the bounds of section 1 as given. We re-proved z(13,20) ≤ 125 in the earlier record, from z(12,20) ≤ 120 and z(13,19) ≤ 120. The bound z(14,19) ≤ 128 is taken from the literature.
- Searches 1 and 2 share `fast.c`: search 2 uses it throughout, and search 1 uses it for step 1 and for splitting. An error there could affect both.
