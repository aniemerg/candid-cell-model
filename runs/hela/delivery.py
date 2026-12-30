"""Turn paid chains into delivered enzymes on the HeLa clock.

This is a partition of Program's totals. States count immature chains and
oligomer particles, in HeLa U. Free monomers are the difference from the
total. All states of a chain turn over at the same intrinsic hazard and
dilute at the realized growth rate. An n-mer retires intact at that hazard.

Use the reaction graph and symmetry convention in runs.oligomerization.
Donor association numbers are relative choices. In this sensitivity model
the default association of 1 is assigned 6/(µM h), dissociation of 0.05
is assigned 0.3/h, and a delivery step has a mean wait of 10 min. These
are assumptions. They do not calibrate T or U for any other process.
"""

from dataclasses import dataclass

import numpy as np
from scipy.optimize import root


@dataclass(frozen=True)
class Route:
    gene: str
    waits: tuple[str, ...] = ()
    steps: tuple[tuple[int, int, int], ...] = ()
    site: str = "cytosol"
    association: float = 1.0
    dissociation: float = 0.05
    occupancy: float = 0.0
    particles: bool = False
    product: str = ""
    rate_factors: tuple[float, ...] = ()


DIMER = ((1, 1, 2),)
TETRAMER = (*DIMER, (2, 2, 4))
# l10_got1 P17174 releases cytosolic chains directly. l03_got2 P00505
# imports chains before pairing. For l03_mdh2 P40926 the added presequence
# transit is an assumption (compare matrix_delivery in l03_tfam_import).
# Each dimer has two sites. PLP and chaperone availability are implicit in
# these reference rates. Neither reaction duplicates the net shuttle.
REDOX = (
    Route("GOT1", (), DIMER, association=1.0, product="active_got1_sites"),
    Route("GOT2", ("matrix_entry",), DIMER, "matrix", 0.5, product="active_got2"),
    Route("MDH2", ("matrix_entry",), DIMER, "matrix", 2.0, product="active_mdh2"),
)


def _steady(total, loss, steps, on, off, occ):
    """Steady precursor and particle amounts for a given mature chain total."""
    if not steps:
        return ()
    if steps == DIMER:
        # Balance k_on * free^2 / (1 + 2*occ*free) against loss of
        # competent chains. Bisection also handles strong crowding.
        lo, hi = 0.0, total
        for _ in range(60):
            m = (lo + hi) / 2
            if on * m * m < (off + loss) * (total - m) * (1 + 2 * occ * m):
                lo = m
            else:
                hi = m
        return (on * m * m / ((1 + 2 * occ * m) * 2 * (off + loss)),)
    # For the rarer multi-step routes, find a nonnegative stationary
    # partition once. Solve in fractions of total chains to avoid small
    # abundances relaxing the residual criterion.
    sizes = np.array([1, *(s for _, _, s in steps)])
    def balance(fractions):
        p = dict(zip(sizes, total * fractions / sizes, strict=True))
        d = {s: -loss * p[s] for s in sizes}
        for a, b, n in steps:
            v = on * p[a] * p[b] / ((1 + (a == b)) * (1 + occ * (p[a] + p[b]))) - off * p[n]
            d[a] -= v
            d[b] -= v
            d[n] += v
        return [sum(fractions) - 1.0, *(s * d[s] / total for s in sizes[1:])]
    for guess in (np.ones(len(sizes)) / len(sizes), np.eye(len(sizes))[0], np.eye(len(sizes))[-1]):
        x = root(balance, guess, tol=1e-11).x
        if np.min(x) >= -1e-13 and np.max(np.abs(balance(x))) < 1e-10:
            return total * np.maximum(x[1:], 0.0) / sizes[1:]
    raise ValueError(f"No stationary assembly partition at {total:g} U for {steps}")


@dataclass(frozen=True)
class Partition:
    free: np.ndarray
    immature: np.ndarray
    bound: np.ndarray
    competent: np.ndarray


class Delivery:
    """One batched reaction graph with unique chain, stage and particle indices."""

    def __init__(self, program, routes, matrix_pl, *, rate_h=6.0):
        self.routes = tuple(routes)
        self.genes = tuple(r.gene for r in routes)
        if len(set(self.genes)) != len(routes):
            raise ValueError("Assign one physical route per protein")
        self.indices = np.array([program.genes.index(g) for g in self.genes], dtype=int)
        self.intrinsic = program.intrinsic[self.indices]
        self.u = program.c.copies_per_u
        self.totals = program.chains[self.indices] / self.u
        self.rate_h = rate_h
        self.n = len(routes)
        # Allocate wait states first. The first wait receives completed chains.
        waits, heads, following, start = [], [], [], []
        rates = []
        loss = self.intrinsic + program.c.growth
        mature = self.totals.copy()
        for i, r in enumerate(routes):
            if r.waits:
                heads.append(len(waits))
            for j, stage in enumerate(r.waits):
                if j:
                    following.append(len(waits))
                waits.append(i)
                rates.append(rate_h * (r.rate_factors[j] if r.rate_factors else 1.0))
                amount = mature[i] * loss[i] / (rates[-1] + loss[i])
                start.append(amount)
                mature[i] -= amount
        self.waits = np.asarray(waits, dtype=int)
        self.rates = np.asarray(rates)
        self.heads = np.asarray(heads, dtype=int)
        self.clients = self.waits[self.heads]
        self.following = np.asarray(following, dtype=int)
        self.delayed_genes = tuple(self.genes[i] for i in self.clients)
        self.wait_count = len(waits)

        # Concentration for on-rates is amol/pL in the actual compartment.
        # In compartments with no volume estimate use cytosolic-equivalent
        # concentration as an effective proxy, stated here rather than
        # interpreting donor parameters as concentration measurements.
        left, right, sizes, owner, final = [], [], [], [], []
        assoc, dissoc, crowding = [], [], []
        for i, r in enumerate(routes):
            ratio = program.c.cytosol_pl / matrix_pl if r.site == "matrix" else 1.0
            on, off, occ = r.association * rate_h * ratio, r.dissociation * rate_h, r.occupancy * ratio
            pool = {1: i}
            for a, b, n in r.steps:
                if a + b != n or n in pool or min(a, b) < 1:
                    raise ValueError(f"Invalid assembly {r.gene}")
                left.append(pool[a])
                right.append(pool[b])
                pool[n] = self.n + len(sizes)
                sizes.append(n)
                owner.append(i)
                assoc.append(on / (1 + (a == b)))
                dissoc.append(off)
                crowding.append(occ)
            if r.steps:
                final.append(len(sizes) - 1)
                start.extend(_steady(mature[i], loss[i], r.steps, on, off, occ))
        self.owner = np.asarray(owner, dtype=int)
        self.left, self.right = np.asarray(left, dtype=int), np.asarray(right, dtype=int)
        self.sizes = np.asarray(sizes, dtype=int)
        self.final = np.asarray(final, dtype=int)
        self.homomers = self.owner[self.final]
        self.on, self.off, self.occ = map(np.asarray, (assoc, dissoc, crowding))
        self.start = np.asarray(start)
        self.size = len(start)
        self.reference = self.partition(self.start, self.totals).competent
        if np.any(self.reference <= 0):
            raise ValueError("Every reference enzyme must have a positive available population")

    def partition(self, state, totals):
        immature = np.bincount(self.waits, state[:self.wait_count], minlength=self.n)
        particles = state[self.wait_count:]
        bound = np.bincount(self.owner, self.sizes * particles, minlength=self.n)
        free = totals - immature - bound
        competent = free.copy()
        competent[self.homomers] = self.sizes[self.final] * particles[self.final]
        return Partition(free, immature, bound, np.maximum(competent, 0.0))

    def activity(self, totals, partition, activity):
        """Preserve reference HeLa capacity of existing effective reactions.

        Only the active *fraction* relative to the original preparation
        rescales the old chain-based law. New kinetics use competent sites
        in absolute U directly, without this normalization.
        """
        ratio = np.divide(partition.competent, totals, out=np.zeros(self.n), where=totals > 0)
        adjusted = activity.copy()
        adjusted[self.indices] *= ratio * self.totals / self.reference
        return adjusted

    def flux(self, state, partition, completions, growth_h, delivered=None, terminal=None, *, intrinsic=None):
        loss = (self.intrinsic if intrinsic is None else intrinsic[self.indices]) + growth_h
        immature = state[:self.wait_count]
        exits = self.rates * np.maximum(0.0, immature)
        if delivered is not None:
            exits[self.heads] = delivered
        if terminal is not None:
            tails, grants = terminal
            exits[tails] = grants
        dp = -exits - loss[self.waits] * immature
        dp[self.heads] += completions[self.clients] / self.u
        dp[self.following] += exits[self.following - 1]
        particles = state[self.wait_count:]
        pool = np.maximum(0.0, np.concatenate((partition.free, particles)))
        a, b = pool[self.left], pool[self.right]
        net = self.on * a * b / (1 + self.occ * (a + b)) - self.off * np.maximum(0.0, particles)
        # Each event consumes one of each input (twice for a symmetric
        # pair). Monomers are derived from totals, so only material in
        # intermediate particles needs explicit substrate debits.
        debit = np.bincount(self.left, net, minlength=len(pool))
        debit += np.bincount(self.right, net, minlength=len(pool))
        dc = net - debit[self.n:] - particles * loss[self.owner]
        return np.concatenate((dp, dc))

    def readouts(self, state, partition, completions, *, detailed=None, delivered=None, terminal=None):
        p = partition
        results = dict(
            min_free_chain_u=float(p.free.min()),
            min_delivery_u=float(state.min()),
            immature_chains_u=float(p.immature.sum()),
            oligomer_chains_u=float(p.bound.sum()),
            delivered_enzymes=self.n,
            oligomer_enzymes=len(self.homomers),
        )
        release = completions / self.u
        tails = np.r_[self.heads[1:], self.wait_count] - 1
        release[self.clients] = self.rates[tails] * state[tails]
        if delivered is not None:
            single = tails == self.heads
            release[self.clients[single]] = delivered[single]
        if terminal is not None:
            indices, grants = terminal
            release[self.waits[indices]] = grants
        for j, r in enumerate(self.routes):
            g = r.gene
            if detailed is not None and g not in detailed:
                continue
            results[g + "_immature_u"] = p.immature[j]
            results[g + "_free_u"] = p.free[j]
            results[g + "_assembled_chains_u"] = p.bound[j]
            results[g + "_competent_u"] = p.competent[j]
            results[g + "_delivered_u_h"] = release[j]
            if r.steps:
                results[g + "_particles_u"] = p.competent[j] / r.steps[-1][2]
        return results
