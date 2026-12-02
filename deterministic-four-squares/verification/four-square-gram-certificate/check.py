"""Check both directions of the ternary Gram certificate using exact integers."""
import importlib.util
import json
from hashlib import sha256
from itertools import product
from math import gcd, isqrt, prod
from pathlib import Path

HERE = Path(__file__).resolve().parent
DECODER = HERE.parent / "four-square-halfsize-factor" / "check.py"
spec = importlib.util.spec_from_file_location("halfsize_decoder", DECODER)
decoder = importlib.util.module_from_spec(spec)
spec.loader.exec_module(decoder)


def bezout_pair(a, b):
    r, s = abs(a), abs(b)
    x0, x1, y0, y1 = 1, 0, 0, 1
    while s:
        q, new_s = divmod(r, s)
        r, s = s, new_s
        x0, x1 = x1, x0 - q*x1
        y0, y1 = y1, y0 - q*y1
    return r, x0 if a >= 0 else -x0, y0 if b >= 0 else -y0


def bezout_three(z):
    g, a, b = bezout_pair(z[0], z[1])
    h, c, e = bezout_pair(g, z[2])
    assert h == 1
    return [c*a, c*b, e]


def dot(x, y):
    return sum(a*b for a, b in zip(x, y))


def cross(x, y):
    return [x[1]*y[2]-x[2]*y[1], x[2]*y[0]-x[0]*y[2], x[0]*y[1]-x[1]*y[0]]


def encode(z):
    h = gcd(*z)
    z = [v//h for v in z]
    t = dot(z, z)
    if t == 1:
        return h, t, 1, 0, 0
    q = bezout_three(z)
    r = cross(z, q)
    content = gcd(*r)
    r = [v//content for v in r]
    k = bezout_three(r)
    s = cross(z, k)
    assert cross(r, s) == z and dot(z, q) == 1 and dot(r, q) == 0
    a = dot(r, r)
    return h, t, a, dot(r, s) % a, dot(s, q) % t


def decode(certificate):
    h, t, a, b, v = certificate
    c, rem1 = divmod(b*b+t, a)
    w, rem2 = divmod(1+a*v*v, t)
    assert rem1 == rem2 == 0
    j = [[c*w-v*v, -b*w, b*v], [-b*w, a*w, -a*v], [b*v, -a*v, t]]
    rows, _ = decoder.orthonormal_basis(j)
    return [h*sum(r[i]*j[i][2] for i in range(3)) for r in rows]


def check_single_prime_certificates():
    """Use an exhaustive square-root table as a finite oracle, including nonsquares."""
    limit = 1200
    examples = []
    largest = 0
    count = 0
    for d in range(1, limit + 1):
        if d % 4 not in (1, 2):
            continue
        roots = {x*x % d: x for x in range(d)}
        for ell in decoder.small_primes(d.bit_length()):
            if gcd(ell, d) != 1 or decoder.legendre(-d, ell) != 1:
                continue
            rho = roots.get(-ell % d)
            if rho is None:
                continue
            b = next(x for x in range(ell) if (x*x+d) % ell == 0)
            v = rho*pow(ell, -1, d) % d
            three = decode((1, d, ell, b, v))
            assert dot(three, three) == d
            if ell > largest:
                largest = ell
                examples.append({"d": d, "ell": ell, "b": b, "rho": rho, "v": v, "triple": three})
            count += 1
            break
        else:
            raise AssertionError(f"No certificate in the finite scan for {d}")
    return {"limit": limit, "tested": count, "maximum_first_prime": largest, "new_maxima": examples}


def run():
    hashes = sha256()
    count = 0
    largest = 0
    for z in product(range(-6, 7), repeat=3):
        if not any(z):
            continue
        certificate = encode(z)
        recovered = decode(certificate)
        assert dot(z, z) == dot(recovered, recovered)
        hashes.update((str((z, certificate, recovered))+"\n").encode("ascii"))
        count += 1
        largest = max(largest, certificate[2])
    remainders = 0
    for d in range(1, 10001):
        if d%4 in (1, 2):
            x = 2*d + int(d%2 == 0)
            u = x*x+d
            assert isqrt(u) == x and (u-1)//2%2 == x%2 and u-x*x == d
            remainders += 1
    primes = (3931, 3181, 2539, 2063)
    assert all(p > 3 and all(p % j for j in range(2, isqrt(p) + 1)) for p in primes)
    d = 3*prod(primes)
    assert d % 4 == 1 and all(d % p == 0 and d % (p*p) for p in primes)
    fixed_coefficients = [1 + x*x for x in range(129)]
    assert all(any(pow(-a, (p-1)//2, p) == p-1 for p in primes) for a in fixed_coefficients)
    return {
        "status": "PASS",
        "script_sha256": sha256(Path(__file__).read_bytes()).hexdigest(),
        "decoder_sha256": sha256(DECODER.read_bytes()).hexdigest(),
        "signed_triples": count,
        "coordinate_range": [-6, 6],
        "largest_a": largest,
        "roundtrip_sha256": hashes.hexdigest(),
        "positive_remainders_up_to_10000": remainders,
        "single_prime_finite_root_oracle": check_single_prime_certificates(),
        "blocked_gram_coefficients": {"list": "1+x^2 for 0<=x<=128", "d": d, "primes": primes},
    }


if __name__ == "__main__":
    report = run()
    (HERE/"results.json").write_text(json.dumps(report, indent=2)+"\n", encoding="utf-8")
    print(json.dumps(report))
