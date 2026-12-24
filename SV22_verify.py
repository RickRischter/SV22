"""Section 8. Run python3 SV22_verify.py with python-flint installed."""
from collections import Counter
from math import comb
from flint import nmod_mat

P = 101
if not __debug__:
    raise RuntimeError("Run without -O so that all assertions are checked.")


def M(a, b):
    return comb(a+2, 2)*comb(b+2, 2)


def orders(a, b):
    h, remainder = divmod(M(a, b), a+b+1)
    return h, h + int(remainder != 0)


def points(a, b, h):
    # Random coordinates could also be tried. The explicit choice c_j = j^j
    # modulo 101 makes every matrix reproducible. Its rank is checked below.
    # Restart at j=1 for each matrix, using a+b entries per point.
    result = []
    for i in range(h):
        first = i*(a+b) + 1
        c = [pow(j, j, P) for j in range(first, first+a+b)]
        x = (1, *c[:a])
        y = (1, *c[a:])
        result.append((x, y))
    assert len(set(result)) == h
    return result


# The entries in a row, with the monomials in lexicographic index order.
def quadrics(z):
    return [z[i]*z[j] for i in range(len(z)) for j in range(i, len(z))]


def derivative(z, k):
    # d(z_i z_j)/d z_k, including the factor 2 when i = j = k.
    return [(i == k)*z[j] + (j == k)*z[i]
            for i in range(len(z)) for j in range(i, len(z))]


def tensor(v, w):
    return [(a*b) % P for a in v for b in w]


def A(a, b, h):
    """Bidegree (2,2). One value and a+b affine partials per point."""
    rows = []
    for x, y in points(a, b, h):
        assert len(x) == a+1 and len(y) == b+1 and x[0] == y[0] == 1
        X, Y = quadrics(x), quadrics(y)
        rows.append(tensor(X, Y))
        for i in range(1, a+1):
            rows.append(tensor(derivative(x, i), Y))
        for j in range(1, b+1):
            rows.append(tensor(X, derivative(y, j)))
    assert len(rows) == h*(a+b+1) and len(rows[0]) == M(a, b)
    return nmod_mat(rows, P)

def janus(u, w, t):
    for k in range(1, u//2 + 1):
        n = (w+1)*(w+2)//(w+2*k)
        if n >= 2 and t <= k*n:
            return True
    return False

def geometric_test(u, w, q, t):
    """Test t ambient double points, including q supports on H."""
    assert 0 <= q <= t
    k = (w-u+2)//2
    if w >= u-2 and q <= (u-1)*k and t <= (u+1)*(w-u+2)//2:
        return "Arachne improved"

    if janus(u, w, t):
        return "Janus"

    if u % 2 == 1:
        k = (u+1)//2
        n = (w+1)*(w+2)//(u+w+1)
        if n >= 2 and q <= (k-1)*n and t <= k*n:
            return "Janus improved"

    return None


def mixed(u, w, lower, upper):
    """One cut for both orders. Set lower=upper to test just one."""
    p, q = divmod(M(u-1, w), u+w)
    if lower-p-q < w+1:
        return None
    return geometric_test(u, w, q, upper-p)


def ordinary(u, w, sign):
    """Ordinary Horace with Janus, sign 0 for lower and 1 for upper."""
    h = orders(u, w)[sign]
    p = orders(u-1, w)[sign]
    s = h-p

    trace = M(u-1, w) - p*(u+w)
    residual = (u+1)*comb(w+2, 2) - p - s*(u+w+1)
    if not (s >= w+1 and janus(u, w, s)):
        return False

    if sign == 0:
        return trace >= 0 and residual >= 0
    else:
        return trace <= 0 and residual <= 0


def verify():
    cases = []

    def direct(a, b):
        for h in sorted(set(orders(a, b))):
            cases.append((a, b, h, min(h*(a+b+1), M(a, b))))

    # Proposition 8.1. The argument for every b >= 10 is in the paper.
    for b in range(5, 10):
        direct(3, b)
    assert len(cases) == 9

    # Proposition 8.2. Only the part of the line needed here is stored.
    # Pairs established geometrically, conditional on the
    # success of the direct rank computations performed below.
    known = {(3, b) for b in range(5, 70)}
    pairs = [(a, b) for a in range(4, 70) for b in range(a, 70)]
    assert sum(len(set(orders(a, b))) for a, b in pairs) == 4170
    counts = Counter()
    reversed_cuts = Counter()
    for a, b in sorted(pairs, key=lambda pair: (sum(pair), pair[0])):
        lower, upper = orders(a, b)
        method = None
        cuts = [(a, b)] if a == b else [(a, b), (b, a)]
        for u, w in cuts:
            if tuple(sorted((u-1, w))) in known:
                method = mixed(u, w, lower, upper)
                if method:
                    if u > w:
                        reversed_cuts[method] += 1
                    break

        if method is None:
            separate = True

            for sign, h in enumerate((lower, upper)):
                success = False

                for u, w in cuts:
                    if tuple(sorted((u-1, w))) not in known:
                        continue

                    if mixed(u, w, h, h) or ordinary(u, w, sign):
                        success = True
                        break

                if not success:
                    separate = False
                    break

            if separate:
                method = "Separate orders"
            else:
                direct(a, b)
                method = "Direct"

        # The induction is conditional on the direct checks queued below.
        counts[method] += 1
        known.add((a, b))

    assert counts == {"Arachne improved": 746, "Janus": 1449,
                      "Janus improved": 11,
                      "Separate orders": 2, "Direct": 3}

    assert reversed_cuts == {"Janus": 4, "Janus improved": 1}
    assert sum(counts.values()) == 2211 and len(cases) == 9 + 4

    # Proposition 8.3. Upper bounds on the dimension of the kernel.
    for b, h, bound in [(3, 13, 9), (3, 14, 3), (3, 15, 1),
                        (4, 18, 6), (4, 19, 1)]:
        cases.append((3, b, h, M(3, b)-bound))
    assert len(cases) == len(set(cases)) == 18

    print("Finite triangle (2211 pairs)")
    for method in sorted(counts):
        print(f"  {method:<20} {counts[method]:4d}")
    print()
    print("Bidegree (2,2) over F_101. The factor dimensions are a and b.")
    print("Each matrix evaluates values and first derivatives at h points.")
    print()
    header = (f"{'a':>2} {'b':>2} {'h':>3} {'Rows':>6} {'Columns':>7}"
              f"  {'Rank required':>13} {'Rank computed':>13}")
    print(header)
    print("-" * len(header))
    for a, b, h, target in sorted(cases):
        matrix = A(a, b, h)
        rank = matrix.rank()
        print(f"{a:2d} {b:2d} {h:3d} {matrix.nrows():6d} {matrix.ncols():7d}"
              f"  {target:13d} {rank:13d}", flush=True)
        assert rank == target, (a, b, h, target, rank)
    print("OK: 2211 pairs and 18 ranks verified.")


if __name__ == "__main__":
    verify()
