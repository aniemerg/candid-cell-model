"""CPX-2572 includes TTLL1 and NICN1 with unresolved copy numbers.
doi:10.1038/s41467-026-73195-w supports additional components in
holo-TPGC and inactivity of lone TTLL1. Resolve the four inputs
previously bundled in l12_tpgs1.rest as one functional set each.
The common allotment is bookkeeping only. No isolated tetramer or
direct interfaces inferred.

Replace prepacked inputs with loose sets. Compare satellite occupancy,
TTLL1 glutamate demand and TTLL6 substrate at varied NICN1. Count one
of each through rest, handed-off partners and assembled enzyme.
Only l12_ttll1 turns over the active complex or charges ligation ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tpgs1 import rest
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SatelliteComplement(Component):
    source = (
        "Assume joint availability over a short assembly pulse "
        "at 1 T for unit inputs as for TPGS2. Separate free protein "
        "loss from subsequent holoenzyme turnover."
    )
    catalyst: Stock = reads_amount(U)
    nic: Stock = reads_amount(U)
    tbc: Stock = reads_amount(U)
    kiaa: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * U * T), nonnegative=True)
    gather = cycle(rate=capture * catalyst * nic * tbc * kiaa, publish_extent=True,
                   per_cycle=[spend(1, catalyst), spend(1, nic), spend(1, tbc), spend(1, kiaa), form(1, ready)])


names = ("ttll1", "nicn1", "tbc1d19", "kiaa1841")
ttll1, nic, tbc, kiaa = states = tuple(cell.stock(cytosol, "unassembled_" + n, U) for n in names)
parts: tuple[Component, ...] = (
    SatelliteComplement(catalyst=ttll1, nic=nic, tbc=tbc, kiaa=kiaa, ready=rest),
    *(component for n, s in zip(names, states) for component in (
        Access(pool=s).named("unassembled_" + n + "_access"),
        synthesis(s, 0 * U / T, source="Optional loose TPGC input."),
        degradation(s, 0.05 / T, source="Borrow 20 T free lifetime from TPGS1."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
