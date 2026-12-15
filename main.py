#!/usr/bin/env python3
"""Crack 128 Big Numbers: fastest Python factorer.

Reads one batch file /input/<id>.in (line 1 is N, then N integers X,
1 <= N <= 128, 2 <= X <= 2^62 - 1) and writes one line per X to
/output/<id>.out: the prime factors of X in non-decreasing order, each
repeated as often as it divides X, separated by single spaces.

Speed strategy (cap is 0.75 s per test, Python start included, and the
ranking is by CPU time among entries that pass every hidden test):
  * small factors below 1000 are found with a single gcd against the
    primorial 2*3*5*...*997 (one C-level gcd instead of 168 Python
    trial divisions); the gcd's own factors are then peeled off, which
    stops as soon as the remaining gcd is prime;
  * perfect squares and cubes are split with isqrt / a float cube-root
    candidate before any rho work, so p^2 and p^3 never reach rho;
  * primality is a deterministic Miller-Rabin test: bases [2, 7, 61]
    below 2^32, and the seven bases [2, 325, 9375, 28178, 450775,
    9780504, 1795265022] that decide every integer below 2^64 above
    that (strong pseudoprimes to small prime bases are still caught);
  * remaining composites are split with Pollard's rho, Brent cycle
    search, a gcd every 128 steps, polynomial x^2 + c with c = 1, 2, ...
    retried deterministically if a batch ever collapses to n itself;
  * repeated inputs are answered from a cache, input is split and
    converted once, output is joined once.

Standard input is never read and nothing is printed: the grader closes
stdin and ignores stdout. Paths can be overridden for local testing
with --input-dir/--output-dir or MAKEFUN_INPUT_DIR/MAKEFUN_OUTPUT_DIR.
The output directory is only created when missing, never deleted.
"""

import os
import sys
from math import gcd, isqrt


def _small_primes(limit=1000):
    """Primes below limit, by a bytearray sieve (slice assignment)."""
    sieve = bytearray(b"\x01") * limit
    sieve[0:2] = b"\x00\x00"
    for i in range(2, isqrt(limit) + 1):
        if sieve[i]:
            step = sieve[i * i :: i]
            sieve[i * i :: i] = b"\x00" * len(step)
    return [i for i in range(2, limit) if sieve[i]]


SMALL_PRIMES = _small_primes()
PRIMORIAL = 1
for _p in SMALL_PRIMES:
    PRIMORIAL *= _p
del _p

# Deterministic Miller-Rabin bases (see module docstring).
BASES_SMALL = (2, 7, 61)
BASES_64 = (2, 325, 9375, 28178, 450775, 9780504, 1795265022)


def is_prime(n):
    """Deterministic primality for n < 2^64; n has no factor < 1000."""
    if n < 1000000:
        # A composite would have a prime factor <= sqrt(n) < 1000.
        return n > 1
    d = n - 1
    s = (d & -d).bit_length() - 1
    d >>= s
    bases = BASES_SMALL if n < 4294967296 else BASES_64
    for a in bases:
        if a % n == 0:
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


def pollard_brent(n):
    """A nontrivial factor of composite n (no factor below 1000)."""
    c = 1
    while True:
        y = 2
        r = 1
        q = 1
        g = 1
        x = y
        ys = y
        while g == 1:
            x = y
            for _ in range(r):
                y = (y * y + c) % n
            k = 0
            while k < r and g == 1:
                ys = y
                lim = 128 if r - k > 128 else r - k
                if lim == 128:
                    # The usual full batch, unrolled by four: this loop
                    # is the hot path on hard semiprimes.
                    for _ in range(32):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                else:
                    for _ in range(lim):
                        y = (y * y + c) % n
                        q = q * (x - y) % n
                g = gcd(q, n)
                k += 128
            r <<= 1
        if g == n:
            # The batch caught both factors at once: walk it again
            # one step at a time from where the batch started.
            while True:
                ys = (ys * ys + c) % n
                g = gcd(x - ys, n)
                if g > 1:
                    break
        if g != n:
            return g
        c += 1  # deterministic retry with the next polynomial


def _split(m, out):
    """Append the prime factors of m (no factor < 1000) to out."""
    stack = [m]
    while stack:
        m = stack.pop()
        if m == 1:
            continue
        root = isqrt(m)
        if root * root == m:
            stack.append(root)
            stack.append(root)
            continue
        if m > 1000000000:
            cand = round(m ** (1 / 3))
            for r in (cand - 1, cand, cand + 1):
                if r > 1 and r * r * r == m:
                    stack.append(r)
                    stack.append(r)
                    stack.append(r)
                    break
            else:
                r = 0
            if r:
                continue
        if is_prime(m):
            out.append(m)
            continue
        d = pollard_brent(m)
        stack.append(d)
        stack.append(m // d)


def factor_line(n):
    """Prime factors of n as one space-separated line (no newline)."""
    out = []
    g = gcd(n, PRIMORIAL)
    if g > 1:
        if g & 1 == 0:
            # All the 2s at once via the trailing-zero count.
            tz = (n & -n).bit_length() - 1
            out.extend([2] * tz)
            n >>= tz
            g >>= 1
        for p in SMALL_PRIMES:
            if g == 1 or n == 1:
                break
            if p == 2:
                continue
            if p * p > g:
                p = g  # what is left of the gcd is itself prime
                g = 1
            elif g % p:
                continue
            else:
                g //= p
            while n % p == 0:
                out.append(p)
                n //= p
    if n > 1:
        _split(n, out)
        out.sort()
    return " ".join(map(str, out))


def solve(data):
    """Parse one batch (bytes) and return the answers as bytes."""
    nums = list(map(int, data.split()))
    count = nums[0] if nums else 0
    cache = {}
    lines = []
    append = lines.append
    for n in nums[1 : 1 + count]:
        line = cache.get(n)
        if line is None:
            line = factor_line(n)
            cache[n] = line
        append(line)
    return ("\n".join(lines) + "\n").encode()


def main(argv):
    input_dir = os.environ.get("MAKEFUN_INPUT_DIR") or "/input"
    output_dir = os.environ.get("MAKEFUN_OUTPUT_DIR") or "/output"
    i = 1
    while i < len(argv):
        arg = argv[i]
        if arg == "--input-dir" and i + 1 < len(argv):
            input_dir = argv[i + 1]
            i += 2
        elif arg.startswith("--input-dir="):
            input_dir = arg[12:]
            i += 1
        elif arg == "--output-dir" and i + 1 < len(argv):
            output_dir = argv[i + 1]
            i += 2
        elif arg.startswith("--output-dir="):
            output_dir = arg[13:]
            i += 1
        else:
            i += 1

    names = sorted(name for name in os.listdir(input_dir)
                   if name.endswith(".in"))
    if not names:
        print(f"main.py: no .in batch in {input_dir}", file=sys.stderr)
        return 1
    in_name = names[0]
    with open(os.path.join(input_dir, in_name), "rb") as fh:
        data = fh.read()
    result = solve(data)
    os.makedirs(output_dir, exist_ok=True)
    with open(os.path.join(output_dir, in_name[:-3] + ".out"), "wb") as fh:
        fh.write(result)
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
