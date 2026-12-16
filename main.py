import sys
from math import gcd, isqrt

_SMALL_PRIMES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37, 41, 43, 47)
# Product of the primes up to 47. One gcd against it tells us whether any
# small factor exists at all, which is cheaper than trial-dividing every
# large prime or semiprime by each small prime in turn.
_PRIMORIAL = 614889782588491410
# Deterministic Miller-Rabin bases for every integer below 2**64.
_BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def _is_prime(n):
    """Deterministic Miller-Rabin test, exact for n < 2**64."""
    if n < 2:
        return False
    if not n & 1:
        return n == 2
    # Below this bound the first four prime bases are already exact, which
    # covers the prime factors Pollard-Brent typically hands back.
    bases = (2, 3, 5, 7) if n < 3215031751 else _BASES_64
    d = n - 1
    s = ((d & -d).bit_length() - 1)
    d >>= s
    for a in bases:
        a %= n
        if a == 0:
            continue
        x = pow(a, d, n)
        if x == 1 or x == n - 1:
            continue
        for _ in range(s - 1):
            x = x * x % n
            if x == n - 1:
                break
        else:
            return False
    return True


def _rho(n):
    """Return a non-trivial factor of the odd composite n (Pollard-Brent)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        ys = y
        x = y
        # Brent cycle search: anchor x, advance y in blocks of doubling
        # length, and take one gcd per batch of 128 differences. The inner
        # loops are unrolled by four and the batch product q is reduced
        # modulo n only every fourth step; both measurably cut the cost of
        # the millions of iterations a 31-bit factor needs.
        while g == 1 and r < 524288:
            x = y
            for _ in range(r >> 2):
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
                y = (y * y + c) % n
            for _ in range(r & 3):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = r - k
                if lim > 128:
                    lim = 128
                for _ in range(lim >> 2):
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q *= x - y
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                for _ in range(lim & 3):
                    y = (y * y + c) % n
                    q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == 1:
            # Unlucky polynomial: far past the expected search length for a
            # factor below 2**31, so restart with the next constant.
            c += 1
            continue
        if g == n:
            # The batch caught both factors at once; replay it step by step
            # to isolate a single one.
            g = 1
            while g == 1:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
            if g == n:
                c += 1
                continue
        return g


def _factor(n, mult, fac):
    """Add the prime factorisation of n into fac, exponents scaled by mult."""
    if n == 1:
        return
    root = isqrt(n)
    if root * root == n:
        # Prime squares and square semiprimes never reach rho.
        _factor(root, mult * 2, fac)
        return
    if _is_prime(n):
        fac[n] = fac.get(n, 0) + mult
        return
    d = _rho(n)
    _factor(d, mult, fac)
    _factor(n // d, mult, fac)


_cache = {}


def _sigma(x):
    """Sum of all positive divisors of x."""
    cached = _cache.get(x)
    if cached is not None:
        return cached
    fac = {}
    n = x
    if gcd(n, _PRIMORIAL) > 1:
        for p in _SMALL_PRIMES:
            if p * p > n:
                # What remains has no factor at or below its square root
                # among the primes already tried, so it is prime.
                fac[n] = fac.get(n, 0) + 1
                n = 1
                break
            if n % p == 0:
                e = 0
                while n % p == 0:
                    n //= p
                    e += 1
                fac[p] = e
                if n == 1:
                    break
    if n > 1:
        _factor(n, 1, fac)
    result = 1
    for p, e in fac.items():
        if e == 1:
            result *= p + 1
        elif e == 2:
            result *= p * p + p + 1
        else:
            result *= (p ** (e + 1) - 1) // (p - 1)
    _cache[x] = result
    return result


def main():
    data = sys.stdin.buffer.read().split()
    if not data:
        return
    count = int(data[0])
    values = [int(tok) for tok in data[1:1 + count]]
    sys.stdout.write("\n".join(str(_sigma(v)) for v in values) + "\n")


if __name__ == "__main__":
    main()
