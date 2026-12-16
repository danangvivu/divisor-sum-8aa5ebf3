import os
from math import gcd, isqrt, prod

PRIMES = (
    2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47, 53, 59, 61, 67,
    71, 73, 79, 83, 89, 97, 101, 103, 107, 109, 113, 127, 131, 137, 139, 149,
    151, 157, 163, 167, 173, 179, 181, 191, 193, 197, 199, 211, 223, 227, 229,
    233, 239, 241, 251, 257, 263, 269, 271, 277, 281, 283, 293, 307, 311, 313,
    317, 331, 337, 347, 349, 353, 359, 367, 373, 379, 383, 389, 397, 401, 409,
    419, 421, 431, 433, 439, 443, 449, 457, 461, 463, 467, 479, 487, 491, 499,
    503, 509, 521, 523, 541, 547, 557, 563, 569, 571, 577, 587, 593, 599, 601,
    607, 613, 617, 619, 631, 641, 643, 647, 653, 659, 661, 673, 677, 683, 691,
    701, 709, 719, 727, 733, 739, 743, 751, 757, 761, 769, 773, 787, 797, 809,
    811, 821, 823, 827, 829, 839, 853, 857, 859, 863, 877, 881, 883, 887, 907,
    911, 919, 929, 937, 941, 947, 953, 967, 971, 977, 983, 991, 997,
)
PRIMORIAL = prod(PRIMES)


def jacobi(a, n):
    a %= n
    t = 1
    while a:
        while a % 2 == 0:
            a //= 2
            r = n & 7
            if r == 3 or r == 5:
                t = -t
        a, n = n, a
        if a & 3 == 3 and n & 3 == 3:
            t = -t
        a %= n
    return t if n == 1 else 0


def is_prime(n):
    # Baillie-PSW: a strong Miller-Rabin test to base 2 plus a strong
    # Lucas test.  No counterexample below 2^64 exists (the range has
    # been checked exhaustively), so this decides every n here, and it
    # is faster than seven Miller-Rabin bases because most composites
    # fail the first pow and primes pay one pow plus the Lucas ladder
    # instead of seven pows.  The caller has already removed every
    # prime factor below 1000 and checked n is not a square, so n is
    # odd, not a square, and above 10^6 here.
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    x = pow(2, d, n)
    if x != 1 and x != n - 1:
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    D = 5
    while True:
        j = jacobi(D, n)
        if j == -1:
            break
        if j == 0:
            return abs(D) >= n
        D = -(D + 2) if D > 0 else -(D - 2)
    Q = (1 - D) // 4
    dd = n + 1
    ss = (dd & -dd).bit_length() - 1
    dd >>= ss
    # Lucas sequences U_k, V_k with P = 1, tracking Q^k alongside,
    # built bit by bit from k = 1 up to k = dd.
    U = 1
    V = 1
    Qk = Q % n
    for bit in bin(dd)[3:]:
        U = U * V % n
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if bit == "1":
            t = U + V
            if t & 1:
                t += n
            new_u = t // 2
            if new_u >= n:
                new_u -= n
            t = (D * U + V) % n
            if t & 1:
                t += n
            V = t // 2
            U = new_u
            Qk = Qk * Q % n
    if U == 0 or V == 0:
        return True
    for _ in range(ss - 1):
        V = (V * V - 2 * Qk) % n
        Qk = Qk * Qk % n
        if V == 0:
            return True
    return False


def rho(n):
    # Pollard's rho with Brent's cycle search.  The product of differences
    # is reduced modulo n only every eight steps, which is measurably
    # cheaper than a modular multiplication on every step, and a gcd is
    # taken every 128 steps.  The constant depends on n and is never 1,
    # so the planted x^2 + 1 from 2 failures do not apply; a failed run
    # retries with the next constant.
    c = 2 + (n >> 11) % 1000
    while True:
        y = 2
        r = 1
        g = 1
        x = y
        ys = y
        while g == 1 and r <= 1 << 21:
            x = y
            i = r
            while i >= 8:
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                i -= 8
            for _ in range(i):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                q = 1
                i = lim
                while i >= 8:
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    q %= n
                    i -= 8
                while i:
                    y = (y * y + c) % n
                    q *= x - y
                    i -= 1
                q %= n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
        if 1 < g < n:
            return g
        c += 1


def sigma(x):
    factors = {}
    g = gcd(x, PRIMORIAL)
    n = x
    if g > 1:
        for p in PRIMES:
            if p * p > g:
                break
            if g % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                factors[p] = e
                while g % p == 0:
                    g //= p
                if g == 1:
                    break
        if g > 1:
            # g is a prime below 1000 (the loop stopped at p*p > g), or a
            # product of two such primes both above the stopping point is
            # impossible because their product would exceed g itself only
            # when each is at most sqrt(g); the loop covers those.
            e = 0
            while n % g == 0:
                n //= g
                e += 1
            factors[g] = e
    stack = [(n, 1)] if n > 1 else []
    while stack:
        m, mult = stack.pop()
        if m == 1:
            continue
        r = isqrt(m)
        if r * r == m:
            stack.append((r, mult * 2))
            continue
        if m < 1000000 or is_prime(m):
            factors[m] = factors.get(m, 0) + mult
            continue
        r = round(m ** (1.0 / 3.0))
        if r * r * r == m:
            stack.append((r, mult * 3))
            continue
        d = rho(m)
        stack.append((d, mult))
        stack.append((m // d, mult))
    total = 1
    for p, e in factors.items():
        total *= (pow(p, e + 1) - 1) // (p - 1)
    return total


def main():
    in_dir = os.environ.get("MAKEFUN_INPUT_DIR", "/input")
    out_dir = os.environ.get("MAKEFUN_OUTPUT_DIR", "/output")
    name = ""
    for entry in os.listdir(in_dir):
        if entry.endswith(".in"):
            name = entry
            break
    with open(os.path.join(in_dir, name), "rb") as fh:
        data = fh.read()
    values = list(map(int, data.split()))
    cache = {}
    out = []
    for x in values[1:1 + values[0]]:
        v = cache.get(x)
        if v is None:
            v = sigma(x)
            cache[x] = v
        out.append(str(v))
    with open(os.path.join(out_dir, name[:-3] + ".out"), "w") as fh:
        fh.write("\n".join(out) + "\n")


main()
