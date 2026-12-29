"""R-HSA-3321975. Canonical H2A competes with H2A.Z for acetyl donor.

PMID 39088653 supports H2A and H4 substrates of human TIP60. Choose
K5 as a representative H2A site already tracked for EP300. The site
assignment is provisional. Approximate eligible K5 by its free fraction
among four H2A equivalents times exposed canonical K119-free dimers.
Ignore correlations between positions. No direct effect of K119ub
on enzyme activity inferred.

Reuse assembled KAT5 and the existing NuA4 localization proxy, with
no additional H4 flux. Use the same rapidly exchanging donor as the
H2A.Z K7 branch. At equal donor and local signal, SRCAP replacement
decreases canonical substrate and increases available variant. Both
routes return one CoA per transfer. Neither consumes a dimer.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_naa80 import donor, coa
from runs.contributions.l07_ep300tails import k5, k5ac
from runs.contributions.l07_h4 import kat5
from runs.contributions.l07_nua4 import nua4_local
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import h2a


class CanonicalH2ATransfer(Component):
    source = "Borrow K7 rate 0.3/(U² T) at full 1 U NuA4 association and full K5 availability."
    enzyme: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    canonical: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    acetyl: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(0.3 / (U * U * T), nonnegative=True)
    transfer = cycle(
        rate=activity * enzyme * acetyl * canonical * (local / (1 * U)) * (substrate / (4 * U)),
        per_cycle=[move(1, substrate, product), move(1, acetyl, released)], publish_extent=True,
    )


parts: tuple[Component, ...] = (
    RemodelerAccess(pool=k5).named("h2ak5_access"),
    CanonicalH2ATransfer(enzyme=kat5, local=nua4_local, canonical=h2a, substrate=k5,
                         product=k5ac, acetyl=donor, released=coa),
)
start: dict[Stock, Quantity] = {}
