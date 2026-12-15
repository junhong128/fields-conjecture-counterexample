# Computational checks

[Return to the note](README.md) · [Written derivation](derivation.md) · [Input matrices](generators.txt)

All programs use the same group. In each sum a conjugacy class contributes one column, irrespective of the size of the class. The checks share mathematical ingredients and the proposed values were known during preparation of this note.

## 1. Integer arithmetic in the center of the group algebra

Run `python3 check_case1.py` with Python 3.9 or later and assertions enabled. The [script](check_case1.py) uses the standard library. Compare the [saved output](check-output.txt).

| Degree | Characters | Sum of degrees | Sum of entries |
|---:|---:|---:|---:|
| 1 | 4 | 4 | 48 |
| 2 | 2 | 4 | 18 |
| 5 | 16 | 80 | 0 |
| 10 | 8 | 80 | 0 |
| 12 | 2 | 24 | 118 |
| **Total** | **32** | **192** | **184** |

Write $N=|G|$, let $C_i$ be a conjugacy class with representative $x_i$, and write $K_i$ for its sum in the complex group algebra. The program closes the four matrices under multiplication modulo five and finds conjugacy classes using the generators. For each $i,j$ it counts the elements $y\in C_j$ with $x_i y\in C_h$. Multiplying the count by $|C_i|/|C_h|$ gives the coefficient of $K_h$ in $K_iK_j$. Conjugation makes the count independent of the choice of $x_i$ and makes the coefficient constant on $C_h$.

On the irreducible module of character $\chi$ and degree $d$, the class sum $K_i$ acts by $|C_i|\chi(x_i)/d$ by Schur's lemma and the trace. The center has one coordinate for each irreducible. See [central characters and class multiplication](https://mathvideos.org/representation-theory-of-finite-groups-i/rtfg-i-notes-3-2/).

Let $i^*$ index the class of inverses of $C_i$. Form the central elements

$$
B=\sum_i\frac{N}{|C_i|}K_i,\qquad U=\sum_i\frac{N}{|C_i|}K_iK_{i^*}.
$$

On the coordinate for $\chi$, the scalar for $B$ is $N/d$ times the row sum. The scalar for $U$ is $N^2/d^2$, by row orthogonality. The script takes a proposed set $S=\{1,2,5,10,12\}$ and verifies that the polynomial $\prod_{d\in S}(X-N^2/d^2)$ annihilates $U$. A missing degree would violate this test because distinct positive degrees have distinct eigenvalues. The program also checks rejection of an incomplete degree list for the symmetric group on three letters.

For $d\in S$, interpolate the polynomial equal to one at $N^2/d^2$ and zero at all other proposed eigenvalues. Evaluating it at $U$ gives a projection $P_d$. Taking traces of multiplication operators on the center, $\operatorname{tr}(P_d)$ counts the irreducibles of degree $d$, and $(d/N)\operatorname{tr}(B P_d)$ gives their total row sum. The program clears denominators and checks every required integer division.

## 2. Computing individual rows over finite fields

Run `python3 checks/check_modular.py` with the same Python requirements. This [second script](checks/check_modular.py) uses separate matrix and class arithmetic. It derives the degrees from the class multiplication matrices without a proposed list. The [recorded run](checks/modular-output.txt) used primes 3001, 3061 and 3121.

The group has exponent 60. Each prime $p$ exceeds $2N$ and satisfies $p\equiv 1\pmod{60}$, so the required roots of unity lie in the prime field. The script splits the commuting class multiplication operators into common eigenspaces. It checks all the resulting eigenvectors against every class matrix. A normalized vector has entries $w_i=|C_i|\chi(x_i)/d$ reduced modulo $p$. Row orthogonality gives

$$
\sum_i\frac{w_iw_{i^*}}{|C_i|}=\frac{N}{d^2}.
$$

The degree is uniquely determined by this congruence in the range $1\le d\le\sqrt{N}$. The calculation recovers each character entry modulo $p$, checks row orthogonality and sums each row. A row sum is the multiplicity of that character in the conjugation representation and hence an integer from $0$ to $N/d$. This follows by taking the inner product with the conjugation character, whose value at $x$ is the centralizer order. The residue therefore determines the exact integer row sum. See [Ayyer, Dey and Paul, Section 2](https://arxiv.org/html/2406.06036v1) for the conjugation interpretation.

The three runs agree on all pairs of degrees and row sums with their multiplicities. They are repeated tests of one algorithm.

## 3. Original GAP calculation

The [GAP program](checks/verify_1500_matrix.g) constructs the matrices over the field with five elements, converts to a permutation representation, and computes the irreducible characters with `IrrDixonSchneider`. The [archived output](checks/verify_1500_matrix.out) comes from my initial matrix verification run. It reports group order 1,500, center order five, 32 classes, degree sum 192 and table sum 184.

The GAP script uses $P$ and $H$ for the Heisenberg group and its complement, respectively. These correspond to $H$ and $K$ in the [mathematical derivation](derivation.md).

To reproduce that calculation with GAP and the requisite group routines installed, run `gap -q < checks/verify_1500_matrix.g`. Compare the generated matrices and aggregate totals. The order of classes and formatting may vary. The recorded GAP output was retained from the original calculation.
