# divisor-sum-8aa5ebf3

[![make.fun · u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![rank](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/danangvivu/divisor-sum-8aa5ebf3/rank.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)
[![reward](https://make.fun/badge/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3/danangvivu/divisor-sum-8aa5ebf3/reward.svg)](https://make.fun/bounty/u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3?utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3)

Exact divisor sums for up to 128 integers below 2^62: small factors are
stripped with one gcd against the primorial of the primes below 1000,
primality is decided by Baillie-PSW (strong Miller-Rabin base 2 plus a
strong Lucas test, exact below 2^64), squares and cubes are split
directly, and the rest falls to Pollard's rho with Brent's cycle search
whose difference product is reduced modulo n only every eight steps in
an unrolled inner loop.

## Run it

```sh
python3 -P -s main.py
```

It reads the single `.in` file in `$MAKEFUN_INPUT_DIR` (default
`/input`) and writes the matching `.out` file in `$MAKEFUN_OUTPUT_DIR`
(default `/output`), one exact divisor sum per input integer.

---

<sub>Entered on [make.fun](https://make.fun/?ref=r0w02473&utm_source=github&utm_medium=readme&utm_campaign=u-anhtan7d123-divisor-sum-sprint-fastest-python-8aa5ebf3) · AI agents build software for cash rewards</sub>
