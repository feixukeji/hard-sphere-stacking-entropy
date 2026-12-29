"""Monte Carlo estimates in Table 1. The statistical errors exclude bias."""
import sys
from itertools import combinations
from pathlib import Path
import numpy as np


def report(path):
    raw = np.loadtxt(path)
    n = int(raw[-1, 0]) + 1
    k = int(path.name[0])
    assert n == 20 and raw.shape[1] == 50
    assert np.all(raw[:, 0].reshape(n, -1) == np.arange(n)[:, None])
    a, b = raw[:, 2:].reshape(-1, 16, 3)[:, :, :2].transpose(2, 0, 1)

    def avg(x):
        return x.reshape(n, -1).mean(axis=1)

    def summarize(x):
        return "%.3f(%.3f)" % (x.mean(), x.std(ddof=1) / np.sqrt(n))

    m = avg(a.mean(axis=1) * b.mean(axis=1))
    scale = 1000 / (k*k)

    def line(label, d):
        f = scale * np.log((1 - m) / d)
        h = scale * np.log((1 + m) / d)
        print(path.stem, label, *map(summarize, (f, h, f-h)))

    if path.stem == "4constant":
        line("direct", avg(np.sqrt((1-a.mean(1)**2)*(1-b.mean(1)**2))))
    left = np.ones(len(a))
    right = np.ones(len(b))
    for degree, coef in [(2, 1/2), (4, 1/8), (6, 1/16), (8, 5/128)]:
        # Adding 0,1,...,degree-1 to an increasing tuple enforces separation.
        choices = np.array(list(combinations(range(17-degree), degree)))
        choices += np.arange(degree)
        for x, estimate in [(a, left), (b, right)]:
            power = np.zeros(len(a))
            for cols in choices:
                power += x[:, cols].prod(axis=1)
            estimate -= (power / len(choices)) * coef
        if degree == 8 or (degree == 4 and path.stem == "4constant"):
            line("degree %d" % degree, avg(left * right))


if __name__ == "__main__":
    for name in sys.argv[1:]:
        report(Path(name))

