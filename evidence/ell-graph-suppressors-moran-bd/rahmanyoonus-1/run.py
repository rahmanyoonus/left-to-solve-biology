"""Exact Bd fixation functions for uniform k-subsets on ell graphs.

Based on woud420-2 (PR 344) and the work credited in README.md.
Adapted material under CC BY-SA 4.0. See README.md for the proof.
"""
import json
import os
import sys
from fractions import Fraction
from itertools import product
from math import comb, gcd, lcm, prod
from operator import add, mul
from random import Random

os.environ["OPENBLAS_NUM_THREADS"] = "1"
os.environ["OMP_NUM_THREADS"] = "1"
os.environ["MKL_NUM_THREADS"] = "1"

import numpy as np

N_MAX = 70
if not __debug__:
    raise RuntimeError("Assertions must be enabled")


def chain(n):
    """State labels count mutants in A, B and their respective tips."""
    def canon(t):
        i, j, a, b = t
        return min(tuple(t), (j, i, b, a))

    sizes = (n, n, 1, 1)
    all_counts = product(*(range(x + 1) for x in sizes))
    ordered = sorted((t for t in all_counts if t == canon(t)), key=lambda t: (sum(t), t))
    states = ordered[1:-1]
    index = {t: j for j, t in enumerate(states)}
    C, rows, rhs = [], [], []
    # Possible parent groups per target group. A parent of opposite type
    # in the target's own group is always a distinct vertex.
    sources = ((0, 1, 2), (0, 1, 3), (0, 3), (1, 2))
    scale = (n + 1, n + 1, 2*n, 2*n)
    for x in states:
        resident = tuple(m - v for m, v in zip(sizes, x))
        C.append(index[canon(resident)])
        rates = []
        for step, parents, targets in ((-1, resident, x), (1, x, resident)):
            out = {}
            for k, count in enumerate(targets):
                rate = count * sum(scale[s] * parents[s] for s in sources[k])
                if rate:
                    y = list(x)
                    y[k] += step
                    j = index.get(canon(y), -1)
                    out[j] = out.get(j, 0) + rate
            rates.append(out)
        down, up = rates
        g = gcd(*down.values(), *up.values())
        rows.append((sum(down.values()) // g, sum(up.values()) // g,
                     *([(j, v//g) for j, v in d.items() if j >= 0] for d in rates)))
        rhs.append(up.get(-1, 0) // g)
    for i, (ld, ud, down, up) in enumerate(rows):
        j = C[i]
        assert C[j] == i and 0 < ld == rows[j][1] and ud > 0
        assert all(k < i and w > 0 for k, w in down)
        assert all(k > i and w > 0 for k, w in up)
        assert {C[k]: w for k, w in down} == dict(rows[j][3])
        assert ud == rhs[i] + sum(w for k, w in up)
        assert ld == rhs[j] + sum(w for k, w in down)
    return states, rows, C, rhs, index[(0, 1, 0, 0)], index[(0, 0, 0, 1)]


def labeled_solve(matrix):
    """Integer elimination on the augmented system, then rational substitution."""
    N = len(matrix)
    for i, pivot in enumerate(matrix):
        a = pivot[i]
        for row in matrix[i+1:]:
            if i in row:
                b = row[i]
                values = {k: a*row.get(k, 0) - b*pivot.get(k, 0) for k in row.keys() | pivot.keys()}
                div = gcd(*values.values())
                row.clear()
                row.update((k, v//div) for k, v in values.items() if v)
    x = [Fraction(0) for _ in matrix] + [Fraction(-1)]
    for i in reversed(range(N)):
        a = matrix[i].pop(i)
        x[i] = -sum((v*x[k] for k, v in matrix[i].items()), Fraction(0)) / a
    return x[:-1]


def validate(n):
    """Independently solve the raw labeled chain by a trial subspace and verify every row."""
    N = 2*n + 2
    full = (1 << N) - 1
    left = (1 << n) - 1
    right = left << n
    nb = [(left | right | 1 << (2*n + j//n)) ^ (1 << j) for j in range(2*n)]
    nb.extend((left | 1 << (2*n + 1), right | 1 << (2*n)))
    degree = [mask.bit_count() for mask in nb]
    multiple = lcm(*degree)
    # Keep left and right separate here, with no exchange symmetry.
    color = [((m & left).bit_count(), (m & right).bit_count(), m >> (2*n))
             for m in range(full+1)]
    reps = {color[m]: m for m in range(1, full)}
    keys = sorted(reps, key=lambda t: (t[0] == n//2, t[1] == n//2, reps[t].bit_count()))
    idx = {t: k for k, t in enumerate(keys)}
    group = [idx.get(t, -1) for t in color]
    raw = [[] for _ in color]
    for m in range(1, full):
        for j, neigh in enumerate(nb):
            sign = -1 if m & (1 << j) else 1
            parents = neigh & (m if sign > 0 else full ^ m)
            weight = ((parents & (left | right)).bit_count() * (multiple // degree[0])
                      + (parents >> (2*n)).bit_count() * (multiple // degree[-1]))
            if weight:
                raw[m].append((m ^ (1 << j), sign * weight))
    rand = Random(7000+n)
    checks = []
    for j in range(3):
        den = rand.randrange(3, 20)
        num = den*(j+1) + rand.randrange(1, den)
        matrix = []
        for i, key in enumerate(keys):
            row = {i: 0}
            for m, w in raw[reps[key]]:
                v = num*w if w > 0 else -den*w
                row[i] += v
                if m:
                    k = len(keys) if m == full else group[m]
                    row[k] = row.get(k, 0) + (v if m == full else -v)
            matrix.append(row)
        solution = labeled_solve(matrix)
        D = lcm(*(x.denominator for x in solution))
        values = [int(D*x) for x in solution]
        y = [0] + [values[k] for k in group[1:-1]] + [D]
        for m in range(1, full):
            assert sum((num*w if w > 0 else -den*w) * (y[t]-y[m]) for t, w in raw[m]) == 0
        totals = [0]*(N+1)
        for m, v in enumerate(y):
            totals[m.bit_count()] += v
        values = [Fraction(total, D*comb(N,k)) for k,total in enumerate(totals)]
        checks.append((Fraction(num, den), values))
    return checks


def certify(n, data, q):
    """Construct numerator coefficients by an exact triangular solve."""
    states, rows, C, rhs, core, tip = data
    N = 2*n + 2
    D = len(q)-1
    assert D % 2 and q == q[::-1] and min(q) > 0
    den = q.copy()
    count = [comb(N, k) for k in range(N)]
    groups = [[] for _ in range(N)]
    for h, (i, j, a, b) in enumerate(states):
        orbit = comb(n, i)*comb(n, j)*(1 if (i, a) == (j, b) else 2)
        groups[i+j+a+b].append((h, orbit))
    p = [[0]*(D+1) for _ in range(N)]
    for k in range(1, N):
        assert sum(w for _, w in groups[k]) == count[k]
        p[k][D] = count[k]*den[0]

    # At row i, the lower part of v already has the new coefficients.
    # The extra entry v[-1] is the previous coefficient at full fixation.
    v = [0]*(len(rows)+1)
    work = [(i, d, e, down+up+([(-1, rhs[i])] if rhs[i] else []))
            for i, (d, e, down, up) in enumerate(rows)]
    for t in range(1, D//2+1):
        v[-1] = den[t-1]
        for i, d, e, terms in work:
            acc = -e*v[i]
            for j, w in terms:
                acc += w*v[j]
            v[i], rem = divmod(acc, d)
            if rem:
                # Apply a common factor to all coefficients seen so far.
                factor = d//gcd(d, rem)
                v = [x*factor for x in v]
                v[i] += rem*factor//d
                den = [x*factor for x in den]
                p = [[x*factor for x in f] for f in p]
        for k in range(1, N):
            total = sum(w*v[i] for i, w in groups[k])
            p[k][t] = total
            p[N-k][D-t] = count[k]*den[t] - total
        assert p[1][t] == 2*(n*v[core]+v[tip])

    mid = den[D//2]
    u = [mid-v[j] for j in C]
    for i, (d, e, down, up) in enumerate(rows):
        left = d*u[i] - sum(w*u[j] for j, w in down)
        right = e*v[i] - sum(w*v[j] for j, w in up)
        assert left+right == rhs[i]*mid

    for k in range(1, N):
        W = [count[k]*x for x in den] + [0]*N
        # Minus cumulative coefficients of r^(N-k) S_k W - S_N p[k].
        num = p[k]+[0]*(N-1)
        running = part = 0
        positive = False
        for j, x in enumerate(num):
            running += x
            if j >= N-k:
                running -= W[j-N+k]
            if j >= N:
                running += W[j-N] - num[j-N]
            part += running
            assert part >= 0
            positive |= part > 0
        assert part == 0 and positive
    return p, den


# Search parameters only. Guessed common divisors of the determinant
# coefficients, written as exponents in order of increasing small primes.
# Neither the table nor the modular calculation is trusted by certify().
small = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41)
valuations = {
    2: (6, 5),
    3: (11, 8),
    4: (34, 5, 6),
    5: (40, 15, 10),
    6: (56, 28, 1, 8),
    7: (53, 14, 0, 12),
    8: (138, 40, 4),
    9: (146, 81, 21),
    10: (150, 27, 35, 0, 12),
    11: (108, 62, 3, 0, 16),
    12: (278, 101, 0, 4, 0, 14),
    13: (223, 44, 10, 29, 0, 18),
    14: (288, 93, 47, 44),
    15: (231, 154, 77),
    16: (550, 69, 6, 0, 0, 0, 18),
    17: (469, 153, 0, 0, 0, 0, 22),
    18: (470, 296, 18, 0, 0, 0, 0, 20),
    19: (313, 92, 85, 10, 0, 0, 0, 24),
    20: (747, 188, 132, 64, 4),
    21: (555, 292, 10, 94, 45),
    22: (694, 121, 0, 0, 60, 0, 0, 0, 24),
    23: (510, 239, 28, 0, 0, 0, 0, 0, 28),
    24: (1146, 379, 152, 0, 0, 4),
    25: (994, 162, 296, 0, 0, 53),
    26: (964, 359, 15, 18, 0, 68),
    27: (626, 720, 0, 114),
    28: (1437, 189, 40, 165, 0, 0, 0, 0, 0, 30),
    29: (1037, 381, 192, 2, 0, 0, 0, 0, 0, 34),
    30: (1274, 583, 289, 2, 0, 0, 0, 0, 0, 0, 32),
    31: (970, 230, 21, 2, 10, 0, 0, 0, 0, 0, 36),
    32: (2166, 451, 0, 0, 100, 0, 4),
    33: (1701, 703, 54, 28, 131, 0, 69),
    34: (1631, 293, 260, 180, 0, 0, 84),
}


def large_primes(count):
    # The prime selection is only an accelerator. The proof uses no residues.
    out = []
    x = 185_000_001
    while len(out) < count:
        x -= 2
        if any(x % a == 0 for a in (3, 5, 7, 11, 13)):
            continue
        q = x - 1
        while q % 2 == 0:
            q //= 2
        for a in (2, 3, 5, 7, 11):
            y = pow(a, q, x)
            j = q
            while j < x - 1 and y not in (1, x-1):
                y = y*y % x
                j *= 2
            if y != x-1 and j != q:
                break
        else:
            out.append(x)
    return out


def sample(data, primes, s, length):
    states, rows, C, *_ = data
    groups = [[] for _ in range(sum(states[-1])+2)]
    for i, x in enumerate(states):
        groups[sum(x)].append(i)
    # Parity layout: the two neighboring levels form one contiguous slice.
    order = sum(groups[::2] + groups[1::2], [])
    ix = {i: j for j, i in enumerate(order)}
    rng = np.random.default_rng(71)
    start = rng.integers(0, 1000, len(rows))
    z = np.repeat((start + start[C])[order, None], len(primes), 1).astype(float)
    p = np.array(primes, float)
    inv = 1.0/p
    tmp = np.empty((max(map(len, groups)), len(primes)))
    buf = np.empty_like(tmp)
    blocks = []
    scales = {}
    for k, level in enumerate(groups[1:-1], 1):
        src = [ix[i] for i in groups[k-1]+groups[k+1]]
        l, r = min(src), max(src)+1
        m = len(level)
        A = np.zeros((m, r-l))
        diag = np.empty((m, 1))
        scale = np.empty((m, len(p)))
        for u, i in enumerate(level):
            d, e, down, up = rows[i]
            diag[u] = -e
            for j, w in down+up:
                A[u, ix[j]-l] = w
            if d not in scales:
                v = np.array([pow(d, -1, b) for b in primes], float)
                scales[d] = np.where(2*v > p, v-p, v)
            scale[u] = scales[d]
        a = ix[level[0]]
        blocks.append((A, z[l:r], z[a:a+m], diag, scale, tmp[:m], buf[:m]))

    obs = rng.integers(0, len(rows), (s, 4))
    pos = np.array([ix[i] for i in range(len(rows))])
    which = pos[np.hstack([obs, np.array(C)[obs]])]
    out = np.empty((s, length, len(p)), dtype=np.int64)
    for j in range(length):
        if j:
            for A, src, dest, diag, scale, y, b in blocks:
                np.matmul(A, src, out=y)
                np.multiply(diag, dest, out=b)
                y += b
                np.multiply(y, inv, out=b)
                np.rint(b, out=b)
                b *= p
                y -= b
                y *= scale
                np.multiply(y, inv, out=b)
                np.rint(b, out=b)
                b *= p
                np.subtract(y, b, out=dest)
        out[:, j] = z[which].sum(axis=1)
    return out


def fold(a, p):
    # Convert moments of T to moments of T + T^-1.
    m = len(a)
    cur = a % p
    nxt = np.empty_like(cur)
    result = np.empty_like(cur)
    while m:
        result[m-1] = cur[0] % p
        m -= 1
        if m:
            nxt[0] = 2*cur[1]
            np.add(cur[:m-1], cur[2:m+1], out=nxt[1:m])
            if m % 30 == 0:
                nxt[:m] %= p
            cur, nxt = nxt, cur
    return result


def joint_recurrence(samples, d, primes):
    """Multisequence shift-register synthesis, assuming generic pivots."""
    s, length, width = samples.shape
    p = np.array(primes, dtype=np.int64)
    rev = [fold(a, p) for a in samples]
    f = np.zeros((d+1, width), dtype=np.int64)
    f[0] = 1
    hist = [None]*s
    keep = np.ones(width, bool)
    scratch = np.empty_like(f)
    degree = 0
    for t in range(length):
        for i in range(s):
            if t < degree:
                break
            start = length-1-t
            seq = rev[i][start:start+degree+1]
            delta = np.zeros(width, np.int64)
            for a in range(0, degree+1, 256):
                b = min(degree+1, a+256)
                delta += np.einsum('ij,ij->j', f[a:b], seq[a:b])
                delta %= p
            pivot = hist[i]
            if pivot is None:
                new = t+1
            else:
                old_t, old, recip = pivot
                shift = t-old_t
                new = len(old)-1+shift
                change = scratch[:len(old)]
                np.multiply(old, delta*recip % p, out=change)
                change %= p
            if new > d:
                break
            if new > degree:
                keep &= (delta != 0)
                inverse = np.array([pow(v,-1,m) if v else 0
                                    for v,m in zip(delta.tolist(), primes)], np.int64)
                hist[i] = t, f[:degree+1].copy(), inverse
                degree = new
            if pivot is not None:
                target = f[shift:new+1]
                target -= change
                target += (target < 0)*p
    assert degree == d
    return f[:,keep], p[keep]


def propose(data, n, s=3):
    d = (n+1)**2
    det = prod(r[0] for r in data[1])
    scale = det // prod(b**e for b,e in zip(small, valuations[n]))
    width = 8*((int((scale.bit_length()+d+144)/27.4)+8)//8)
    primes = large_primes(width)
    a = sample(data, primes, s, d+(d+s-1)//s)
    residues, p = joint_recurrence(a, d, primes)
    primes = p.tolist()
    mod = prod(primes)
    factors = []
    for m in primes:
        z = mod//m
        factors.append(z*(pow(z,-1,m)*scale % m))
    half = mod//2
    H = [(sum(map(mul,col,factors))+half)%mod-half for col in residues.tolist()]
    assert H[0] == scale
    # Store only the lower half of each palindrome.
    z = [H[0]]
    for j,x in enumerate(H[1:],1):
        z.append(z[-2] if j > 1 else 0)
        z = list(map(add, z, [0,0]+z))
        z[-1] += x
    for i in range(1, len(z)):
        z[i] -= z[i-1]
    assert z.pop() == z[-1]
    g = gcd(*z)
    z = [v//g for v in z]
    return z + z[::-1]


def evaluate(coeffs, x):
    val = 0
    for c in reversed(coeffs):
        val = val*x + c
    return val


def run(N, dump=None):
    n = N//2 - 1
    data = chain(n)
    assert len(data[0]) == (n+1)*(2*n+3)-2
    proposal = propose(data, n)
    p, q = certify(n, data, proposal)
    if N <= 14:
        for r, values in validate(n):
            den = evaluate(q, r)
            for k in range(1, N):
                assert evaluate(p[k], r) == values[k]*comb(N, k)*den
    if dump is not None:
        sys.set_int_max_str_digits(0)
        print(json.dumps({"N": N, "k": dump, "numerator": p[dump],
                          "denominator": [comb(N, dump)*c for c in q]}))
    else:
        print(f"N={N}  k=1..{N-1}  degree={len(q)-1}  passed", flush=True)


if __name__ == "__main__":
    if len(sys.argv) == 1:
        for order in range(6, N_MAX+1, 2):
            run(order)
        print(json.dumps({"interval": [str(N_MAX)]*2}))
    elif sys.argv[1] == "--polynomials" and len(sys.argv) in (3, 4):
        order = int(sys.argv[2])
        k = int(sys.argv[3]) if len(sys.argv) == 4 else 1
        assert 6 <= order <= N_MAX and order % 2 == 0 and 1 <= k < order
        run(order, k)
    else:
        raise SystemExit("usage: run.py [--polynomials N [k]]")
