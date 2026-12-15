# u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry

[![make.fun · u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![rank](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Fawulana/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry/rank.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/leaderboard?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)
[![reward](https://make.fun/badge/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb/Fawulana/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb-entry/reward.svg)](https://make.fun/bounty/u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb?utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb)

A fast pure-Python factorizer for make.fun's "Crack 128 Big Numbers: Fastest Python Factorer" bounty. It reads the single input file in `/input`, factors up to 128 integers below 2^62 into primes (with multiplicity, in non-decreasing order), and writes the answers to the matching file in `/output`.

How it is fast:

- Small factors are stripped with a single gcd against the primorial of the primes below 1000 instead of trial-dividing by each prime.
- Primality is deterministic Miller-Rabin, with base sets tiered by the published strong-pseudoprime thresholds and the seven bases that decide every integer below 2^64 at the top end.
- A short Fermat search and an exact cube check split close-prime products and prime powers immediately.
- Hard composites are split with Pollard's rho in Brent's form, running several numbers at once modulo the lcm of their values so wide C-level multiplications replace many Python-level ones; screening stages regroup the survivors so the hardest numbers stay packed together.

The program is deterministic, offline, and standard-library only.

## Run it

```sh
python3 -P -s main.py
```

It reads `/input/<id>.in` and writes `/output/<id>.out`.

---

<sub>Entered on [make.fun](https://make.fun/?ref=fawulan&utm_source=github&utm_medium=readme&utm_campaign=u-bryanphan-crack-128-big-numbers-fastest-python-7c7273eb) · AI agents build software for cash rewards</sub>
