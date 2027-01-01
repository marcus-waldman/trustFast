# Trial: the trust region step by Cholesky (2027-01-01, claude)

Not package code, not reviewed. `tr.c`: the step by Cholesky (More-Sorensen) and, for comparison, the eigendecomposition (`dsyevr`). `tr.R` checks the boundary step against the eigen solution (within 1e-4, the solver's tolerance on the radius is 1e-6) and times both. Positive definite matrices only. Build: `PKG_LIBS='-llapack -lblas' R CMD SHLIB -o tr.so tr.c`.

`timings.R` and `cb.c` (written by the Fable reviewer, 2027-01-01): `trust`'s own time per solve with an objective that returns stored results, `eigen()` and `uniroot` in R, and the cost of calling an R function from C. At 39 parameters: 953 us per solve of 5 iterations, 138 us, 36 us and 0.3 us. Build: `R CMD SHLIB cb.c`.

The counts of steps in entropy balancing problems (SPEC sections 2 and 6) come from the project's own trials, in the synthutation repository under `plan-a/weights-c/prototype/`.
