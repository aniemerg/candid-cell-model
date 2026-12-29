"""Compare ITPR1 signaling and the optional ITPK1 branch with or without
active neuronal ITPKA at matched PLC input. Each IP3 converted adds one
IP4 and transfers one ATP phosphate. Retain the kinase, buffer protons.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, proportional, reads_amount, share
from runs.contributions.l05_bdkrb2 import ip3
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l12_itpkb import ip4
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CorticalItpka(Component):
    source = (
        "UniProt P23677, RHEA:11020, PMID 15350214 human ITPKA catalytic "
        "domain, soluble Ins(1,4,5)P3 Km 1.1 uM, Vmax 30 umol/min/mg. "
        "Illustrative local scale 1 U IP3 per 1 uM at fixed volume. "
        "No conversion of mass-specific Vmax to cellular turnover. Assume "
        "1/T maximum at unit active kinase per unit product, as for ITPKB, "
        "independent ATP occupancy with 1 U half-saturation. Effective "
        "active amount absorbs calcium/calmodulin and actin recruitment."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    km = parameter(1.1 * U, within=(0.001, 1000))
    half = parameter(1 * U, within=(0.001, 1000))
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(substrate, capacity=ceiling * substrate, grant=proportional)
    charge = cycle(
        rate=turnover * enzyme * substrate / (km + substrate) * atp / (half + atp),
        per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True,
    )


active = cell.stock(cytosol, "active_itpka", U)
parts: tuple[Component, ...] = (
    CorticalItpka(enzyme=active, substrate=ip3, product=ip4, atp=atp_c, adp=adp_c),
    synthesis(active, 0 * U / T, source="Optional cytoskeleton-associated kinase pulse only."),
    degradation(active, 0.1 / T, source="Borrow ITPKB 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
