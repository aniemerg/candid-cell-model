"""Follow cysteine diverted from GCL and uncharged RNA available to NSUN6.
Count both charged forms in sulfur and tRNA totals. Preserve methyl status.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions.l01_nsun6 import bare, marked
from runs.contributions.l05_dtd1 import amp, ppi
from runs.contributions.l06_cth import cysteine
from runs.contributions.l06_wars1 import TrpCharging
from runs.contributions.l10_exchange import atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CysCharging(TrpCharging):
    source = (
        "R-HSA-379887. Reuse WARS1 stoichiometry and 1/(U^3 T) estimate "
        "with cysteine in the amino acid slot. Assume equal rates for "
        "C72 and m5C72 and no NSUN6 access during aminoacyl occupancy."
    )


class CysAccess(Component):
    source = "Assume 2/T access to cysteine and unmodified tRNA."
    amino: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    supply = share(amino, capacity=ceiling * amino, grant=proportional)
    acceptor = share(substrate, capacity=ceiling * substrate, grant=proportional)


active = cell.stock(cytosol, "active_cars1", U)
first = cell.stock(cytosol, "cys_trna_cys_c72", U)
second = cell.stock(cytosol, "cys_trna_cys_m5c72", U)
parts: tuple[Component, ...] = (
    CysAccess(amino=cysteine, substrate=bare),
    *(CysCharging(enzyme=active, trp=cysteine, empty=free, charged=product,
                  atp=atp_c, amp=amp, ppi=ppi).named(name)
      for free, product, name in ((bare, first, "cars1_c72"), (marked, second, "cars1_m5c72"))),
    synthesis(active, 0.025 * U / T, source="Assume 0.5 U CARS1 steady abundance."),
    degradation(active, 0.05 / T, source="Borrow WARS1 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0.5 * U, first: 0 * U, second: 0 * U}
