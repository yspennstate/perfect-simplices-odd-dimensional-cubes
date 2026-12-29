# Perfect simplices in odd-dimensional cubes and the strictness threshold for linear interpolation

Zenodo: [doi:10.5281/zenodo.24708267](https://doi.org/10.5281/zenodo.24708267) (all versions).

Yitzchak Shmalo, Einstein Institute of Mathematics, The Hebrew University of Jerusalem.

The absorption index of a simplex S in the cube Q_n = [-1,1]^n is the least ratio of a homothety about its centre of
gravity that carries S onto a set containing Q_n, and xi_n is its minimum over all simplices in Q_n. Nevskii and Ukhalov
conjectured that xi_n = n for every odd n; this was known for n <= 11 and whenever a Hadamard matrix of order n+1
exists. For odd n the paper builds, from a binary tree, simplices with rational vertices such that Q_n is contained
in nS with every vertex of the cube on the boundary of nS. This gives xi_n = n for every odd n, and perfect simplices
in the sense of Nevskii and Ukhalov in every odd dimension; these were known only for n = 1, 3 and 5. For even n the
same construction gives xi_n <= n + 2/(n+2).

Let theta_n be the least norm of a linear interpolation projector with nodes in Q_n. Nevskii proved
xi_n <= (n+1)(theta_n - 1)/2 + 1 and asked for the least n_0 beyond which the inequality is always strict; it was known
that 8 <= n_0 <= 53. The paper proves n_0 = 8.

- `paper/main.tex`, [`paper/main.pdf`](paper/main.pdf) ([Zenodo version](https://doi.org/10.5281/zenodo.24708268)): the paper (amsart).
- `simplex_checks.py`: builds the tree simplices for 2 <= n <= 21 in exact rational arithmetic and checks their
  absorption index, the boundary condition for odd n, and the eight-dimensional simplex with xi = 225/28.
- `check_constants.py`: the constants of the lower bounds and the gaps for n = 8, ..., 13.
- `n8_step_test.py`: tests each inequality of the eight-dimensional small-entry step on the paper's simplex and on
  random rational perturbations of it.

The scripts use the Python standard library only: run `python simplex_checks.py` and so on.
`SHA256SUMS` holds checksums of the files above.
