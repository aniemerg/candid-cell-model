"""Optional ZnT4 subunit pulse alongside preassembled ZnT4-ZnT10.

Use two U of additional ZnT4 to compare full and absent assembly. Never
draw the subunits already committed to the heterodimer in l08_zinc.
Default empty supplemental supply preserves that original comparison.
Both exchange extents contribute to stored zinc and proton recovery.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions import l08_zinc as z
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ZincDimerization(Component):
    source = (
        "R03 CPX-8429 O14863(2), ECO:0000353. Use the recommended ZnT4 "
        "name despite the discordant SLC30A3 alias. Biochem J 451:155 "
        "(2013), lysosomal zinc accumulation depends on ZnT4 in cells "
        "deficient in TRPML1. Assume dimer alone is competent, irreversible "
        "pairing at a one-T initial subunit depletion time for 2 U pulse. "
        "Assume subunit access up to twice that initial fractional demand."
    )
    subunits: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    pairing = parameter(0.25 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(subunits, capacity=ceiling * subunits, grant=proportional)
    assemble = cycle(
        rate=pairing * subunits * subunits,
        per_cycle=[spend(2, subunits), form(1, active)],
        publish_extent=True,
    )


class ZincAccess(Component):
    source = (
        "Allow two carriers at their reference 1/T zinc depletion each. "
        "Assume a slower acid mobilization ceiling of 1/T, sufficient for "
        "the initial 0.25 U zinc pulse. Share both pools proportionally."
    )
    zinc: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    mobilization = parameter(2 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    zinc_access = share(zinc, capacity=mobilization * zinc, grant=proportional)
    acid_access = share(acid, capacity=release * acid, grant=proportional)


subunits = cell.stock(z.lysosome, "unpaired_znt4", U)
dimer = cell.stock(z.lysosome, "active_znt4_homodimer", U)
assembly = ZincDimerization(subunits=subunits, active=dimer)
# Borrow ZnT2's 2 H+ per zinc estimate and the synthetic rate in l08_zinc.
# Four binding sites per protomer do not determine transport stoichiometry.
transport = z.ZincAntiport(
    carrier=dimer, mobile=z.mobile, stored=z.stored, acid=z.acid, displaced=z.displaced,
).named("znt4_homodimer_exchange")
supply = synthesis(subunits, 0 * U / T, source="Pulse only. Optional additional ZnT4 supply.")
parts: tuple[Component, ...] = (
    assembly, transport, ZincAccess(zinc=z.mobile, acid=z.acid), supply,
    degradation(subunits, 0.1 / T, source="Borrow 10 T mean lifetime from heterodimer."),
    degradation(dimer, 0.1 / T, source="Assume same lifetime after dimer formation."),
)
start: dict[Stock, Quantity] = {subunits: 0 * U, dimer: 0 * U}
