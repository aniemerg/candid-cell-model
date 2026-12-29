"""Compare available ACTB for Arp2/3 and ezrin across AIF1L inputs.

Count two Iba2 subunits per free or attached dimer, one polymer
unit at first contact and two in a bridge. The second contact
represents an adjacent filament. No new polymer is synthesized.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_xirp2 import XinCoverage
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class IbaPair(Component):
    source = (
        "PMID 18699778 human Iba2 homodimerization and actin "
        "crosslinking. Test dimer-first recruitment, 1/(U T) effective "
        "pairing with symmetry absorbed and 0.5/T escape. Calcium fixed."
    )
    chain: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=bind * chain * chain, per_cycle=[spend(2, chain), form(1, dimer)])
    split = cycle(rate=off * dimer, per_cycle=[spend(1, dimer), form(2, chain)])


class IbaBridge(XinCoverage):
    source = "Borrow two sequential 1/(U T) encounters, 2 T dwell at one contact and 4 T at two."


free, dimer, single, bridge = states = tuple(cell.stock(cytosol, name, U) for name in
    ("free_aif1l", "aif1l_dimer", "aif1l_actb", "aif1l_actb_bridge"))
parts: tuple[Component, ...] = (
    IbaPair(chain=free, dimer=dimer),
    Access(pool=dimer).named("aif1l_dimer_access"),
    IbaBridge(mobile=dimer, polymer=filament, single=single, reinforced=bridge),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
