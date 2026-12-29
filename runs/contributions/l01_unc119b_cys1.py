"""Cystin competes with NPHP3 for both UNC119B and ciliary ARL3.

A6NIH7. Reactome R-HSA-5624138 and PMID 22085962 support UNC119B
trafficking of myristoylated clients including CYS1. Use premodified
cytosolic cystin and measure NPHP3 membrane delivery at matched
carrier and ARL3 input. Each loaded state retains a single carrier
and cystin including its myristoyl group. Membrane deposition hands
that carrier to the same ARL3-GTP/RP2 cycle as NPHP3.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, move, reads_amount
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_nphp3 import LoadedTransit
from runs.contributions.l12_unc119b import carrier, busy, switch, delivery
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CystinTransit(LoadedTransit):
    source = (
        "Borrow NPHP3 0.5 T capture at unit input and symmetric 0.5 T "
        "passage times. Assume equal accessibility and 2/T competition "
        "for cytosolic carrier. Ciliary loaded carrier retains 4/T access."
    )


class CystinRelease(Component):
    source = (
        "Assume a 1 T displacement at unit active ARL3 as for NPHP3. "
        "Lump insertion into displacement and neglect membrane loss "
        "over this pulse. Reuse the existing ARL3 sharing rule."
    )
    loaded: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    arl: Stock = reads_amount(U)
    recycling: Stock = reads_amount(U)
    deposit = cycle(rate=delivery.release * loaded * arl,
                    per_cycle=[move(1, loaded, membrane), move(1, arl, recycling)], publish_extent=True)


cargo = cell.stock(cytosol, "myristoylated_cys1", U)
outer = cell.stock(cytosol, "unc119b_cys1", U)
inner = cell.stock(cilium, "unc119b_cys1", U)
membrane = cell.stock(cilium, "membrane_cys1", U)
parts: tuple[Component, ...] = (
    Access(pool=carrier).named("unc119b_access"),
    CystinTransit(cargo=cargo, free=carrier, outer=outer, inner=inner),
    CystinRelease(loaded=inner, membrane=membrane, arl=switch, recycling=busy),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cargo, outer, inner, membrane)}
