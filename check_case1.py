"""
Run with Python 3.9+ (standard library only). Does not read or write any files.
Given four generators and proposed *possible degrees*, compute two sums
using multiplication in the center of the group algebra. Reject an incomplete
degree list. Neither the degree counts nor any character values are inputs.
See method.md for the justification. No novelty claim.
"""
from collections import Counter
from math import prod

if not __debug__:
    raise RuntimeError("Run with assertions enabled.")

# Four generators row major, over F_5.
GENERATORS = [
    ((1,0,1,0),(0,1,0,1),(0,0,1,0),(0,0,0,1)),
    ((1,4,0,0),(0,1,0,0),(0,0,1,1),(0,0,0,1)),
    ((1,0,0,0),(0,0,4,0),(0,1,1,0),(0,0,0,1)),
    ((1,0,0,0),(0,0,2,0),(0,2,0,0),(0,0,0,1)),
]


def identity(n):
    return tuple(tuple(int(i == j) for i in range(n)) for j in range(n))


def multiply(x, y):
    columns = tuple(zip(*y))
    return tuple(tuple(sum(a*b for a,b in zip(row,col)) % 5
                       for col in columns) for row in x)


def inverse(g):
    one = identity(len(g))
    x = one
    for _ in range(2000):  # fail explicitly outside this small example
        y = multiply(x,g)
        if y == one:
            return x
        x = y
    raise ValueError("No inverse found within the check bound.")


def classes(gens):
    actions = [(a,inverse(a)) for a in gens]
    elements = [identity(len(gens[0]))]
    seen = set(elements)
    for x in elements:
        for a in gens:
            y = multiply(x,a)
            if y not in seen:
                seen.add(y)
                elements.append(y)
    index, parts = {}, []
    for x in elements:
        if x in index:
            continue
        orbit = [x]
        index[x] = len(parts)
        for g in orbit:
            for a,b in actions:
                y = multiply(multiply(a,g),b)
                if y not in index:
                    index[y] = len(parts)
                    orbit.append(y)
        parts.append(orbit)
    assert set(index) == seen
    return index, parts


def exact(a,b):
    q,r = divmod(a,b)
    assert r == 0
    return q


def sums(gens, degrees):
    index, parts = classes(gens)
    n, k = len(index), len(parts)
    size = list(map(len,parts))
    # Structure constants. For each C_i fix one representative x.
    # Count x*y in C_h for y in C_j. Multiply by |C_i| and divide
    # by |C_h| to obtain the coefficient of the class sum K_h.
    M = []
    for i,ci in enumerate(parts):
        mat = [[0]*k for _ in range(k)]
        for j,cj in enumerate(parts):
            counts = Counter(index[multiply(ci[0],y)] for y in cj)
            for h,t in counts.items():
                mat[h][j] = exact(t*size[i],size[h])
        M.append(mat)
    assert M[0] == [list(row) for row in identity(k)]
    # Multiplication by two central elements, represented by coefficient vectors.
    # B = sum (n/|C_i|) K_i, U = sum (n/|C_i|) K_i K_{i^-1}.
    B = [exact(n,t) for t in size]
    inv = [index[inverse(c[0])] for c in parts]
    U = [sum(B[i]*M[i][h][inv[i]] for i in range(k)) for h in range(k)]

    def times(x,y):
        return [sum(x[i]*M[i][h][j]*y[j] for i in range(k) for j in range(k))
                for h in range(k)]

    traces = [sum(mat[j][j] for j in range(k)) for mat in M]

    def trace(x):
        return sum(a*b for a,b in zip(x,traces))

    # U acts on the central coordinate for an irrep of degree d by n^2/d^2.
    # Test the supplied support instead of assuming it.
    eigen = {d: exact(n*n,d*d) for d in degrees}
    unit = [1]+[0]*(k-1)

    def factor(x,t):
        return [a-t*b for a,b in zip(times(U,x),x)]

    check = unit
    for t in eigen.values():
        check = factor(check,t)
    if any(check):
        raise ValueError("Incomplete degree support")
    rows = []
    for d,t in eigen.items():
        others = [v for v in eigen.values() if v != t]
        p = unit
        for v in others:
            p = factor(p,v)
        den = prod(t-v for v in others)
        count = exact(trace(p),den)
        # B has eigenvalue n times the row sum divided by d.
        contribution = exact(d*trace(times(B,p)),n*den)
        assert count >= 0 and contribution >= 0
        rows.append((d,count,contribution))
    assert sum(c for d,c,r in rows) == k
    assert sum(c*d*d for d,c,r in rows) == n
    return n, k, rows, sum(r for d,c,r in rows), sum(c*d for d,c,r in rows)


if __name__ == "__main__":
    # Reference and negative controls.
    assert sums([((4,),)], [1])[3:] == (2,2)
    s3 = [((0,1,0),(1,0,0),(0,0,1)), ((0,1,0),(0,0,1),(1,0,0))]
    assert sums(s3, [1,2])[3:] == (5,4)
    try:
        sums(s3,[1])
    except ValueError as exc:
        assert str(exc) == "Incomplete degree support"
    else:
        raise AssertionError("Missing degree escaped detection")
    print("Passed C2, S3 and incomplete-support controls.")
    n,k,rows,s,d = sums(GENERATORS,[1,2,5,10,12])
    print("Group order",n,"   conjugacy classes",k)
    print("degree   count   contribution to table sum")
    for degree,count,total in rows:
        print(f"{degree:6d} {count:7d} {total:11d}")
    print("Table sum",s,"   degree sum",d)
