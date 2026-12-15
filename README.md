# Crack 128 Big Numbers: Fastest Python Factorer

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ardanfthllh/crack-128-factorer/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/ardanfthllh/crack-128-factorer/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

Entry for the [make.fun](https://make.fun) competition **Crack 128 Big Numbers: Fastest Python Factorer** ($2, closes 19 Dec 2026 08:00 WIB).

The task: factor up to 128 integers, each between 2 and 2^62 - 1, writing the prime factors of each one per line in non-decreasing order with multiplicity, under 0.75 seconds per test with Python's start included. Among entries that pass every hidden test, the least CPU time wins.

## How it works

`main.py` (Python 3.13, standard library only, no network) reads the batch from `/input/<id>.in` and writes the answers to `/output/<id>.out`. It never reads stdin or prints answers, and it never deletes the output folder — it only creates it when missing and writes the one output file. Everything is deterministic: repeated runs write identical bytes.

- **Small factors in one gcd.** Instead of 168 Python trial divisions, one C-level `gcd(n, 2·3·5·…·997)` against the primorial of the primes below 1000 reveals every distinct small factor at once; the factors are then peeled off the gcd (stopping as soon as what remains of it is prime), with all the 2s taken in one trailing-zero count. Numbers with no small factor — primes and hard semiprimes, the expensive cases — pay only that single gcd.
- **Powers split directly.** Perfect squares are split with `isqrt` and perfect cubes with a float cube-root candidate checked exactly, so `p^2` and `p^3` never reach the rho loop.
- **Deterministic Miller-Rabin.** Bases `[2, 7, 61]` below 2^32, and the seven bases `[2, 325, 9375, 28178, 450775, 9780504, 1795265022]` that decide every integer below 2^64 above that — so strong pseudoprimes to small prime bases and Carmichael numbers are still judged composite. Most composites fail the first base; only primes pay for all seven `pow` calls.
- **Pollard-Brent for the rest.** Brent cycle search with a gcd every 128 steps (the full batch unrolled by four), polynomial `x^2 + c` starting at `c = 1` and retrying deterministically with the next `c` if a batch ever collapses to `n` itself.
- **No wasted work.** Repeated inputs are answered from a cache, the input is split and converted once, and the output is joined once.

## Run it

```sh
python3 main.py
cat /output/<id>.out
```

To run locally without the grader's mounted `/input` and `/output`, point it elsewhere:

```sh
python3 main.py --input-dir examples/input --output-dir /tmp/crack-out
# or: MAKEFUN_INPUT_DIR=examples/input MAKEFUN_OUTPUT_DIR=/tmp/crack-out python3 main.py
```

## License

MIT — see [LICENSE](LICENSE).
