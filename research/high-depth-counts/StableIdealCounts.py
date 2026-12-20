"""Stable tri-ordinarization counts from normalized ideals."""
from itertools import combinations
import sys


def next_level(level):
    for gaps in level:
        f = max(gaps, default=0)
        m = next(x for x in range(1, f + 2) if x not in gaps)
        for x in range(f + 1, f + m + 1):
            if all(y in gaps or x - y in gaps for y in range(m, x // 2 + 1)):
                yield gaps | {x}


def counts(gaps):
    f = max(gaps)
    m = next(x for x in range(1, f + 2) if x not in gaps)
    requirements = {x: {x-y for y in range(m, x+1) if y not in gaps} for x in gaps}
    good = total = 0
    for k in range(len(gaps) + 1):
        for subset in combinations(gaps, k):
            holes = set(subset)
            if any(not requirements[x] <= holes for x in holes):
                continue
            total += 1
            pos = (i for i in range(1, f + 3) if i not in holes)
            a, b = next(pos), next(pos)
            direct = all(d in gaps or d == m for d in (b, b-a))
            assert direct == (a in gaps or b in gaps)
            good += direct
    return total, good


def main(limit):
    level = [set()]
    print("h semigroups ideals eligible")
    for h in range(1, limit + 1):
        level = list(next_level(level))
        assert len(level) == len({frozenset(gaps) for gaps in level})
        t, c = zip(*(counts(gaps) for gaps in level))
        print(h, len(level), sum(t), sum(c), flush=True)


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 10)
