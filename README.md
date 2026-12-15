# A Candidate Counterexample to Fields' Conjecture on Character Table Sums

**Jun Hong Ong** · [@junhong128](https://github.com/junhong128)  
Computer science undergraduate, Georgia Institute of Technology · Independent research

**v0.1.0 · Candidate counterexample · Independent human review pending**  
Example recorded 14 December 2026 · Note prepared 15 December 2026

The [four matrices](generators.txt) over the field of five elements generate a finite solvable group $G$ whose ordinary complex character table has 32 rows and 32 columns. The calculation gives **192 for the identity column and 184 for the entire table**. The other 31 columns together contribute $-8$.

## The inequality

Write $s(G)$ for the sum of all entries of the character table, with one column per conjugacy class, and $D(G)=\Gamma_e(G)$ for the sum of the irreducible degrees. The identity column contains exactly those degrees. No column is weighted by class size.

Ayyer, Dey and Paul attribute the bound $s(G)\ge D(G)$ to [Fields, Remark 3 after Theorem 2](https://doi.org/10.1090/S0002-9939-1975-0367045-7). The precise target here is the first assertion of [Conjecture 1.1 in their 2024 preprint, version 1](https://arxiv.org/pdf/2406.06036v1#page=2).

| Irreducible characters | Count | Contribution to $D(G)$ | Contribution to $s(G)$ |
|---|---:|---:|---:|
| Lifted from a quotient of order 12 | 6 | 8 | 66 |
| Induced from linear characters of a normal subgroup | 2 | 24 | 118 |
| Nontrivial on a central subgroup of order 5 | 24 | 160 | 0 |
| **Total** | **32** | **192** | **184** |

The third family explains the gap. Multiplication by a central element permutes the columns. In each of these 24 rows it also multiplies all entries by a fixed scalar different from one, for a suitable choice of central element. The only possible row sum is zero. The [derivation](derivation.md) accounts for all 32 characters and proves solvability.

## Why no positive constant suffices

The computed ratio is $184/192=23/24$. In a direct product, conjugacy classes are pairs and irreducible characters are tensor products. Consequently both sums multiply, as shown in [Ayyer, Dey and Paul, Proposition 2.7](https://arxiv.org/html/2406.06036v1). For the direct product of $n$ copies of this group,

$$
\frac{s(G^n)}{D(G^n)}=\left(\frac{23}{24}\right)^n \longrightarrow 0.
$$

For any fixed $c>0$, take $n$ large enough that $(23/24)^n<c$. Then $s(G^n)<cD(G^n)$. Finite direct products preserve solvability. Thus the example rules out every positive universal lower bound on the ratio even among finite solvable groups. The same paper uses direct powers in Proposition 2.9 to obtain arbitrarily large ratios.

## How to check the result

- **By hand.** The [representation-theoretic argument](derivation.md) starts with the matrices and derives both sums without a character table program.
- **With Python.** Run `python3 check_case1.py` and compare the [output](check-output.txt). This uses exact integer arithmetic in the center of the group algebra.
- **By reconstructing individual rows.** Run `python3 checks/check_modular.py` and compare the [output](checks/modular-output.txt). This calculation recovers degrees and row sums using three different primes.
- **With GAP.** The [original GAP script](checks/verify_1500_matrix.g) and its [recorded output](checks/verify_1500_matrix.out) give the initial computation.

Both Python programs use only the standard library, with Python 3.9 or later and assertions enabled. See [computational methods](method.md) for assumptions and reproduction details.

## Scope and review status

This example addresses the universal inequality. It leaves the proposed characterization of equality unresolved. It makes no assertion about minimal order, priority, or the wording of the accepted journal version.

The later checks were performed with the proposed result visible. Independent human review and the search for earlier results remain open.

## Use of AI

Fable 5.2 and GPT 6.3 Astra agents assisted with identifying the counterexample, computational verification, and developing the mathematical arguments.
