# Deriving the two sums from the four matrices

[Return to the note](README.md) · [Matrix entries](generators.txt) · [Computational checks](method.md)

This proposed argument uses ordinary complex representations. Background on induction, complete reducibility, Schur's lemma and character orthogonality is in Thomas Krämer's [Representation Theory, Chapters I and II](https://www-user.tu-chemnitz.de/~kraet/notes/RepTheory.pdf).

## 1. The group and its action

Put $V=\mathbb F_5^2$ and write the matrix below in coordinates $w=(x,y)^t\in V$ and $z\in\mathbb F_5$.

$$
h(w,z)=\begin{pmatrix}
1&-y&x&z\\
0&1&0&x\\
0&0&1&y\\
0&0&0&1
\end{pmatrix}.
$$

Matrix multiplication gives $h(w,z)h(t,r)=h(w+t,z+r+\det(w,t))$. The commutator has central coordinate $2\det(w,t)$. The first two generators project to a basis of $V$ and their commutator generates the center $Z=\{h(0,z)\}$. Thus they generate the group $H$ of all 125 such matrices, with $[H,H]=Z$.

The other generators have diagonal blocks $1,k,1$, with middle blocks

$$
a=\begin{pmatrix}0&-1\\1&1\end{pmatrix},
\qquad b=\begin{pmatrix}0&2\\2&0\end{pmatrix}.
$$

Their determinants are one, so they preserve the alternating form and conjugate $h(w,z)$ to $h(kw,z)$. They satisfy $a^3=b^2=-I$ and $bab^{-1}=a^{-1}$. The matrix $a$ has order six and $b$ has order four, so $b$ lies outside $\langle a\rangle$. These relations reduce every word to one of the twelve distinct elements $a^i,a^ib$ for $0\le i<6$. They therefore present the group $K$ that these matrices generate.

Every nonidentity element of $K$ acts without nonzero fixed vectors. Indeed, a determinant-one matrix in dimension two with a fixed nonzero vector has both eigenvalues one. In characteristic five it is either the identity or has order five, which cannot occur in a group of order twelve. The same fixed-point statement holds on the dual space.

The subgroups $H$ and $K$ meet trivially, so $G=H\rtimes K$ has order 1,500. The subgroup $H$ is solvable since its commutator subgroup is central. The group $K$ has a cyclic subgroup of index two. As an extension of two solvable groups, $G$ is solvable.

## 2. Counting conjugacy classes

The five elements of $Z$ are central in $G$. For nonzero $w$, conjugation by $H$ varies $z$ over the entire field. The remaining classes inside $H$ therefore correspond to the two free $K$-orbits on the 24 nonzero vectors. This gives seven classes over the identity of $K$.

For $k\ne 1$ the map $1-k$ is invertible. Conjugation by $h(t,0)$ changes the vector coordinate in $h(w,z)k$ to $w+(1-k)t$. Thus every such element is conjugate to $h(0,r)k$ for some $r$. A conjugation between two representatives of this form must have zero vector part because the final vector coordinate is zero. The conjugating element therefore preserves the central coordinate. Each nonidentity class of $K$ has precisely five classes of $G$ above it.

In $\langle a\rangle$, conjugation by $b$ pairs each power with its inverse. Outside that subgroup, conjugation by $a$ changes the exponent in $a^ib$ by two, and conjugation by $b$ preserves its parity. The six class representatives of $K$ are $1,a^3,a,a^2,b,ab$. Hence $G$ has $7+5\cdot5=32$ classes.

## 3. The six characters lifted from K

The commutator subgroup of $K$ is $\langle a^2\rangle$, and the abelianization is cyclic of order four. The sum of the four linear characters is four on $\langle a^2\rangle$ and zero elsewhere.

The non-invariant characters of $\langle a\rangle$ form two inverse pairs, with exponents $\pm1$ and $\pm2$ modulo six. Inducing one from each pair gives two irreducibles of degree two. On restriction to $\langle a\rangle$ each has two distinct weight spaces interchanged by $b$, proving irreducibility. For exponent $j=1,2$ its value on $a^i$ is $2\cos(\pi ij/3)$ and it vanishes outside the cyclic subgroup. The six characters exhaust $K$ because their squared degrees sum to twelve.

Each lifted character is constant on all classes above the same class of $K$. Multiply its entries by the number of classes above each representative, then sum.

| Representative | $1$ | $a^3$ | $a$ | $a^2$ | $b$ | $ab$ | Sum upstairs |
|---|---:|---:|---:|---:|---:|---:|---:|
| Classes above | 7 | 5 | 5 | 5 | 5 | 5 | |
| Four linear characters together | 4 | 0 | 0 | 4 | 0 | 0 | 48 |
| First degree-two character | 2 | −2 | 1 | −1 | 0 | 0 | 4 |
| Second degree-two character | 2 | 2 | −1 | −1 | 0 | 0 | 14 |

These characters contribute $8$ to the degree sum and $66$ to the table sum.

## 4. Two induced characters of degree twelve

The 24 nontrivial linear characters of $H$ factor through $V$ and form two free $K$-orbits. Induce a representative $\lambda$ of each orbit from $H$ to $G$. Restricted to $H$, the resulting representation has twelve distinct one-dimensional weight spaces permuted transitively by $K$. An invariant subspace must be a sum of weight spaces, so the representation is irreducible. The disjoint orbits distinguish the two characters.

Each induced character vanishes off $H$ and takes value twelve on each of the five central classes. Its values on the other two classes in $H$ together sum to $\sum_{w\ne 0}\lambda(w)=-1$, because the two orbits visit each nonzero vector exactly once. Each row therefore sums to $5\cdot12-1=59$. These two characters contribute $24$ to the degree sum and $118$ to the table sum.

## 5. The 24 remaining characters

In $H$ alone there are five central classes and one class for each nonzero vector. Of its 29 irreducibles, 25 are linear, since $H/Z$ is abelian of order 25. Each of the four nontrivial characters of $Z$ occurs in the regular representation of $H$. By Schur's lemma each irreducible has a single central character. Thus there is exactly one irreducible for each nontrivial central character. Its degree is five, since each central character has a 25-dimensional space in the regular representation and that dimension is the square of the degree here.

**Extension to the whole group.** Fix one of these irreducible representations $\rho$. Its isomorphism class is invariant under $K$ by uniqueness, since $K$ fixes $Z$ pointwise. Choose intertwiners $A,B$ implementing the actions of $a,b$ on $\rho$. By Schur's lemma, $BAB^{-1}=\alpha A^{-1}$ for a nonzero complex scalar $\alpha$. Multiplying $A$ by a square root of $\alpha^{-1}$ makes $BAB^{-1}=A^{-1}$. Now $B^2=\beta A^3$ for some nonzero $\beta$. Multiplying $B$ by a square root of $\beta^{-1}$ makes $B^2=A^3$ while preserving the first relation. Since $B$ commutes with its square and conjugates $A^3$ to $A^{-3}$, we have $A^6=I$. All the defining relations of $K$ hold. These operators extend $\rho$ to $G$.

Tensor this extension with each of the six irreducibles lifted from $K$. For fixed $\rho$, Schur's lemma forces every $H$-intertwiner between such tensor products to act as the identity on the $\rho$ factor times a map on the multiplicity space. For a $G$-intertwiner that map must intertwine the two $K$ representations. Complete reducibility now gives irreducibility and pairwise distinctness. Different central characters distinguish the four families.

These $4\cdot6=24$ characters contribute $4\cdot5\cdot8=160$ to the degree sum. For each row choose $z\in Z$ with central character value $\omega(z)\ne1$. Multiplying all classes by $z$ permutes the columns while multiplying that row by $\omega(z)$. Its sum must be zero.

## 6. Totals

The three families account for $6+2+24=32$ irreducible characters. This equals the number of conjugacy classes. Their squared degrees sum to $12+2\cdot12^2+4\cdot5^2\cdot12=1500$. Hence

$$
s(G)=66+118+0=184,\qquad D(G)=8+24+160=192.
$$

The [direct-product argument](README.md#why-no-positive-constant-suffices) turns this strict inequality into a family of ratios approaching zero.
