"""Explain a subset of inactive directions by steady-state mass balance.

This is a diagnostic after integration. No reaction is removed from a solve.
The test deliberately relaxes capacities, stock sizes and coupling between
host interfaces. Any direction excluded by this relaxation is impossible
at nonzero *net* flow in the full allocation for the supplied boundaries.
"""

import numpy as np


def directions(g, products):
    """For each MAR column give forward/reverse availability and first blocker.

    An intracellular product has to be consumed by a different reaction.
    An intracellular substrate needs another reaction to supply it. A zero
    net reversible cycle of a column with itself cannot pay either debt.
    Repeat until no additional direction fails this necessary condition.
    """
    s, e = g.s, g.sites
    n, m = len(s.ids), len(s.mids)
    allowed = g.bound > 0.0
    live = np.zeros(2 * n, dtype=bool)
    live[(e.reaction + n * (e.sign < 0))[allowed]] = True
    # Any host input, output, or incorporation product may supply or
    # absorb material freely for this diagnostic. This permissive choice
    # also handles acceptors and a lysosomal stock being filled or drained.
    open_row = np.zeros(m, dtype=bool)
    open_row[g.port.indices] = True
    for key in products:
        open_row[s.met[key]] = True
    col = np.repeat(np.arange(n), np.diff(s.original.indptr))
    internal = ~open_row[s.original.indices] & (s.original.data != 0.0)
    col = col[internal]
    metabolite = np.tile(s.original.indices[internal], 2)
    positive = s.original.data[internal] > 0.0
    makes = np.r_[positive, ~positive]
    direction = np.r_[col, col + n]
    opposite = np.r_[col + n, col]
    explain = ["open"] * (2 * n)
    for j in np.flatnonzero(~live):
        explain[j] = "restricted direction"
    iteration = 0
    while True:
        active = live[direction]
        formed = np.bincount(metabolite[active & makes], minlength=m)
        spent = np.bincount(metabolite[active & ~makes], minlength=m)
        partners = np.where(makes, spent[metabolite], formed[metabolite]) - live[opposite]
        rejected = np.flatnonzero(active & (partners == 0))
        if not len(rejected):
            break
        iteration += 1
        index, first = np.unique(direction[rejected], return_index=True)
        live[index] = False
        for j, p in zip(index, rejected[first], strict=True):
            issue = "no sink for" if makes[p] else "no source for"
            k = metabolite[p]
            explain[j] = f"{issue} {s.chemistry[k]} ({s.mids[k]}), pass {iteration}"
    return live[:n], live[n:], explain[:n], explain[n:], iteration


def inactive(g, products, tracked, used, actual):
    fwd, rev, forward, reverse, iterations = directions(g, products)
    if any(np.any(((v > 1e-6) & ~fwd) | ((v < -1e-6) & ~rev)) for v in actual):
        raise ArithmeticError("An observed net flux contradicts the support analysis")
    groups = []
    for j in range(len(used)):
        if used[j]:
            group = "active"
        elif tracked[j]:
            group = "unused kinetic route"
        elif forward[j] == reverse[j] == "restricted direction":
            group = "restricted"
        elif not (fwd[j] or rev[j]):
            group = "missing balance partner"
        else:
            group = "other unused"
        groups.append(group)
    return (
        groups,
        forward,
        reverse,
        dict(
            passes=iterations,
            reactions={k: groups.count(k) for k in sorted(set(groups))},
            scope="Full allocation only. Ignore all stock and enzyme limits and allow all interfaces and structural products as sources or sinks. A missing partner explains a forced net zero. A surviving direction can still be infeasible.",
        ),
    )
