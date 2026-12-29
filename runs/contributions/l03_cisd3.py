"""P0C7P0 PMID 29259115. Human MiNT carries two [2Fe-2S] clusters.
Use the reported in vitro transfer to apo FDX1 and FDX2 as an
optional route. No constitutive flux or exclusive donor inferred.
Count FDX2 as oxidized upon receipt. FDX1 redox equilibration
remains implicit as in l03_star.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l03_star import fdx1
from runs.contributions.l06_fdxr import oxidized
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class MintTransfer(Component):
    source = (
        "One intact cluster transferred to one apo chain. Assume "
        "equivalent sites and acceptors with 0.5/(U T) per occupied "
        "site, giving one transfer/T per full donor at unit recipient. "
        "Follow a finite preloaded matrix cohort without reloading."
    )
    donor: Stock = reads_amount(U)
    remainder: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    activity = parameter(0.5 / (U * T), nonnegative=True)
    transfer = cycle(rate=activity * donor * apo,
                     per_cycle=[move(1, donor, remainder), move(1, apo, holo)], publish_extent=True)


full, single, empty, apo1, apo2 = (
    cell.stock(matrix, name, U) for name in (
        "cisd3_two_clusters", "cisd3_one_cluster", "apo_cisd3", "apo_fdx1", "apo_fdx2",
    )
)
parts: tuple[Component, ...] = (
    *(MintTransfer(donor=donor, remainder=remainder, apo=apo, holo=holo,
                   activity=0.5 * sites / (U * T)).named(f"mint_{sites}_to_{name}")
      for donor, remainder, sites in ((full, single, 2), (single, empty, 1))
      for apo, holo, name in ((apo1, fdx1, "fdx1"), (apo2, oxidized, "fdx2"))),
    *(Access(pool=pool).named("mint_access_" + label)
      for pool, label in ((full, "full"), (single, "single"), (apo1, "fdx1"), (apo2, "fdx2"))),
)
# Pulse apo1 at fixed apo2 and limiting full. Compare FDXR-dependent
# ACO2 loading with LIAS activity. Loss of 2*full + single counts
# loading events across both recipients, independently of FDX1 loss.
# Assume negligible donor turnover in this short pulse relative to
# human hepatocyte half-lives 168 and 189 h (PMID 29449567 row 885).
start: dict[Stock, Quantity] = {s: 0 * U for s in (full, single, empty, apo1, apo2)}
