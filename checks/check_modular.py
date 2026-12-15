"""Recompute ordinary character degrees and row sums using finite fields.

Adapted from the project’s Burnside–Dixon recheck of 14 December 2026.
This file uses only the Python standard library. Run with assertions enabled.
The three choices of prime check the same input with the same algorithm.
"""
from collections import Counter
from math import gcd, isqrt

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")


def is_prime(n):
    if n < 2:
        return False
    i = 2
    while i * i <= n:
        if n % i == 0:
            return False
        i += 1
    return True


def closure(gens, mul, identity):
    elems = [identity]
    index = {identity: 0}
    i = 0
    while i < len(elems):
        g = elems[i]
        for x in gens:
            h = mul(g, x)
            if h not in index:
                index[h] = len(elems)
                elems.append(h)
        i += 1
    return elems, index


def element_order(g, mul, identity):
    n, h = 1, g
    while h != identity:
        h = mul(h, g)
        n += 1
    return n


def class_data(elems, index, gens, mul, inv):
    N = len(elems)
    cls = [-1] * N
    classes = []
    ginv = [inv(x) for x in gens]
    for i in range(N):
        if cls[i] >= 0:
            continue
        cid = len(classes)
        orb = [i]
        cls[i] = cid
        j = 0
        while j < len(orb):
            g = elems[orb[j]]
            for x, xi in zip(gens, ginv):
                h = index[mul(mul(xi, g), x)]
                if cls[h] < 0:
                    cls[h] = cid
                    orb.append(h)
            j += 1
        classes.append(orb)
    return cls, classes


# ---- linear algebra mod p ----
def rref(rows, p):
    rows = [r[:] for r in rows]
    piv = []
    r = 0
    ncol = len(rows[0]) if rows else 0
    for c in range(ncol):
        pr = None
        for i in range(r, len(rows)):
            if rows[i][c] % p:
                pr = i
                break
        if pr is None:
            continue
        rows[r], rows[pr] = rows[pr], rows[r]
        iv = pow(rows[r][c], p - 2, p)
        rows[r] = [(x * iv) % p for x in rows[r]]
        for i in range(len(rows)):
            if i != r and rows[i][c]:
                t = rows[i][c]
                rr = rows[r]
                rows[i] = [(a - t * b) % p for a, b in zip(rows[i], rr)]
        piv.append(c)
        r += 1
        if r == len(rows):
            break
    return rows[:r], piv


def nullspace(M, p):
    """Vectors c with M c = 0 (M square, list of rows)."""
    n = len(M)
    R, piv = rref(M, p)
    free = [c for c in range(n) if c not in piv]
    basis = []
    for f in free:
        v = [0] * n
        v[f] = 1
        for row, pc in zip(R, piv):
            v[pc] = (-row[f]) % p
        basis.append(v)
    return basis


def charpoly_hessenberg(A, p):
    """Characteristic polynomial mod p, coefficients low -> high, monic."""
    n = len(A)
    H = [[x % p for x in row] for row in A]
    for m in range(1, n - 1):
        i = m
        while i < n and H[i][m - 1] == 0:
            i += 1
        if i == n:
            continue
        if i != m:
            H[i], H[m] = H[m], H[i]
            for r in range(n):
                H[r][i], H[r][m] = H[r][m], H[r][i]
        iv = pow(H[m][m - 1], p - 2, p)
        for i in range(m + 1, n):
            if H[i][m - 1]:
                t = (H[i][m - 1] * iv) % p
                Hm = H[m]
                H[i] = [(a - t * b) % p for a, b in zip(H[i], Hm)]
                for r in range(n):
                    H[r][m] = (H[r][m] + t * H[r][i]) % p
    # recurrence for Hessenberg determinant
    P = [[1]]
    for k in range(1, n + 1):
        prev = P[k - 1]
        cur = [0] * (k + 1)
        for i, c in enumerate(prev):
            cur[i + 1] = (cur[i + 1] + c) % p
            cur[i] = (cur[i] - H[k - 1][k - 1] * c) % p
        t = 1
        for i in range(1, k):
            t = (t * H[k - i][k - i - 1]) % p
            if t == 0:
                break
            f = (H[k - i - 1][k - 1] * t) % p
            if f:
                for j, c in enumerate(P[k - i - 1]):
                    cur[j] = (cur[j] - f * c) % p
        P.append(cur)
    return P[n]


def charpoly_FL_mod(A, p):
    n = len(A)
    c = [1]
    M = [[1 if i == j else 0 for j in range(n)] for i in range(n)]
    for k in range(1, n + 1):
        AM = [[sum(a * b for a, b in zip(row, col)) % p for col in zip(*M)] for row in A]
        tr = sum(AM[i][i] for i in range(n)) % p
        ck = (-tr * pow(k, p - 2, p)) % p
        c.append(ck)
        M = [[(AM[i][j] + (ck if i == j else 0)) % p for j in range(n)] for i in range(n)]
    return list(reversed(c))


def roots_mod(poly, p):
    out = []
    for x in range(p):
        r = 0
        for c in reversed(poly):
            r = (r * x + c) % p
        if r == 0:
            out.append(x)
    return out


def character_table_mod_p(gens, mul, inv, identity, p_min=None, skip_primes=0, log=print):
    elems, index = closure(gens, mul, identity)
    N = len(elems)
    cls, classes = class_data(elems, index, gens, mul, inv)
    k = len(classes)
    reps = [elems[c[0]] for c in classes]
    sizes = [len(c) for c in classes]
    assert sum(sizes) == N
    id_class = cls[index[identity]]
    inv_class = [cls[index[inv(r)]] for r in reps]
    exponent = 1
    for r in reps:
        o = element_order(r, mul, identity)
        exponent = exponent * o // gcd(exponent, o)
    p = max(p_min or 0, 2 * N) + 1
    while not (p % exponent == 1 and is_prime(p) and N % p != 0):
        p += 1
    for _ in range(skip_primes):
        p += 1
        while not (p % exponent == 1 and is_prime(p) and N % p != 0):
            p += 1
    log(f"  |G|={N}  classes={k}  exponent={exponent}  prime p={p}")

    # sparse class matrices: Mj[i] = dict k -> a_{ijk} = #{y in K_j : (g_k y^-1) in K_i}
    def class_matrix(j):
        rows = [dict() for _ in range(k)]
        yinv = [inv(elems[y]) for y in classes[j]]
        for kk in range(k):
            gk = reps[kk]
            for yi in yinv:
                i = cls[index[mul(gk, yi)]]
                rows[i][kk] = rows[i].get(kk, 0) + 1
        return rows

    def apply(Mj, v):
        return [sum(a * v[c] for c, a in row.items()) % p for row in Mj]

    spaces = [([[1 if i == j else 0 for j in range(k)] for i in range(k)], list(range(k)))]
    mats = {}
    order = sorted(range(k), key=lambda j: (sizes[j], j))
    for j in order:
        if all(len(b) == 1 for b, _ in spaces):
            break
        if j == id_class:
            continue
        Mj = class_matrix(j)
        mats[j] = Mj
        new = []
        for basis, piv in spaces:
            d = len(basis)
            if d == 1:
                new.append((basis, piv))
                continue
            images = [apply(Mj, b) for b in basis]
            # R[l][i] = coordinate l of Mj b_i  (basis is in reduced echelon form)
            R = [[images[i][piv[l]] for i in range(d)] for l in range(d)]
            cp = charpoly_hessenberg(R, p)
            if d <= 12:
                assert cp == charpoly_FL_mod(R, p), "Hessenberg / Faddeev-LeVerrier mismatch"
            lams = roots_mod(cp, p)
            tot = 0
            for lam in lams:
                Rl = [[(R[a][b] - (lam if a == b else 0)) % p for b in range(d)] for a in range(d)]
                ns = nullspace(Rl, p)
                vecs = [[sum(cv[l] * basis[l][t] for l in range(d)) % p for t in range(k)] for cv in ns]
                nb, npiv = rref(vecs, p)
                tot += len(nb)
                new.append((nb, npiv))
            assert tot == d, "class matrix not diagonalisable mod p"
        spaces = new
    assert len(spaces) == k and all(len(b) == 1 for b, _ in spaces), "could not split to dimension 1"

    table = []
    degs = []
    for basis, _ in spaces:
        w = basis[0]
        assert w[id_class] % p != 0
        iv = pow(w[id_class], p - 2, p)
        w = [(x * iv) % p for x in w]
        S = sum(w[K] * w[inv_class[K]] * pow(sizes[K], p - 2, p) for K in range(k)) % p
        d2 = (N * pow(S, p - 2, p)) % p
        cands = [d for d in range(1, isqrt(N) + 1) if N % d == 0 and (d * d) % p == d2]
        assert len(cands) == 1, f"degree not determined: {cands}"
        d = cands[0]
        degs.append(d)
        table.append((w, [(d * w[K] * pow(sizes[K], p - 2, p)) % p for K in range(k)]))

    # full verification: every w is a common eigenvector of EVERY class matrix
    for j in range(k):
        Mj = mats.get(j) or class_matrix(j)
        for w, _ in table:
            img = apply(Mj, w)
            assert img == [(w[j] * x) % p for x in w], "not a common eigenvector"
    # row orthogonality mod p
    for a in range(k):
        for b in range(a, k):
            ip = sum(sizes[K] * table[a][1][K] * table[b][1][inv_class[K]] for K in range(k)) % p
            assert ip == (N % p if a == b else 0), "row orthogonality failed"
    assert sum(d * d for d in degs) == N
    log("  checks passed: common eigenvectors of all class matrices, row orthogonality, sum of squared degrees")
    return dict(N=N, k=k, p=p, exponent=exponent, sizes=sizes, reps=reps, degs=degs,
                chars=[t[1] for t in table], id_class=id_class, inv_class=inv_class,
                cls=cls, index=index, elems=elems)


def table_sums(T):
    """Gamma_e = sum of degrees; s = sum of all entries. Row sums are multiplicities in the
    conjugation character, integers in [0, |G|/degree], so they are determined mod p (p > 2|G|)."""
    p, N = T["p"], T["N"]
    rows = []
    for d, ch in zip(T["degs"], T["chars"]):
        r = sum(ch) % p
        assert r <= N // d, "row sum out of range"
        rows.append(r)
    assert sum(d * r for d, r in zip(T["degs"], rows)) == N, "sum degree*rowsum != |G|"
    return sum(T["degs"]), sum(rows), rows


def main():
    # These matrices are the rows in generators.txt, flattened in row order.
    gens = [
        (1,0,1,0, 0,1,0,1, 0,0,1,0, 0,0,0,1),
        (1,4,0,0, 0,1,0,0, 0,0,1,1, 0,0,0,1),
        (1,0,0,0, 0,0,4,0, 0,1,1,0, 0,0,0,1),
        (1,0,0,0, 0,0,2,0, 0,2,0,0, 0,0,0,1),
    ]
    identity = tuple(int(i == j) for i in range(4) for j in range(4))

    def mul(a, b):
        return tuple(sum(a[4*i+t] * b[4*t+j] for t in range(4)) % 5
                     for i in range(4) for j in range(4))

    def inv(a):
        x = identity
        for _ in range(2000):
            y = mul(x, a)
            if y == identity:
                return x
            x = y
        raise ValueError("No inverse found within the bound for this example.")

    previous = None
    for i in range(3):
        data = character_table_mod_p(gens, mul, inv, identity, skip_primes=i)
        D, s, rows = table_sums(data)
        pattern = sorted(Counter(zip(data["degs"], rows)).items())
        result = data["N"], data["k"], pattern, D, s
        if previous is not None:
            assert result == previous
        previous = result
        print("  Table sum", s, "   degree sum", D)
    print("degree   row sum   count")
    for (d, r), multiplicity in pattern:
        print(f"{d:6d} {r:9d} {multiplicity:7d}")


if __name__ == "__main__":
    main()
