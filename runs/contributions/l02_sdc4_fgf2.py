"""PMIDs 8609172 and 22569333. In a permissive endothelial
cohort track SDC4-FGF2-FGFR1 macropinocytic uptake. Assume active
RhoG and Rab5 throughout the pulse. Follow surface PLCG1 capacity
only. Uptake does not imply termination of endosomal signaling.
Omit separate uptake of free receptors and clathrin recruitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_sdc1_fgf2 import SyndecanFgfContact, fgf2
from runs.contributions.l05_fgfr1 import FgfrOne, surface, free, product, atp_c, adp_c
from runs.contributions.l06_sdc4_actn1 import tail
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class EndothelialUptake(Component):
    source = (
        "Assume uptake after receptor activation and PLCG1 release "
        "if docked. Take 2 T mean surface residence, twice the "
        "PLCG1 capture time at unit free PLCG1."
    )
    surface: Stock = reads_amount(U)
    internal: Stock = reads_amount(U)
    transit = parameter(0.5 / T, nonnegative=True)
    uptake = flow(source=surface, target=internal, rate=transit * surface, publish_total=True)


bound, unit, pair, active, docked, internal = states = tuple(
    cell.stock(cytosol, "sdc4_fgf2_" + label, U)
    for label in ("bound", "fgfr1", "fgfr1_pair", "fgfr1_py766", "fgfr1_plcg1", "macropinosome")
)
parts: tuple[Component, ...] = (
    SyndecanFgfContact(receptor=tail, matrix=fgf2, bound=bound).named("sdc4_hs_fgf2"),
    *(Access(pool=pool).named("sdc4_fgfr1_" + label) for label, pool in (
        ("presentation", bound), ("unit", unit), ("surface", active), ("docked", docked),
    )),
    FgfrOne(receptor=surface, ligand=bound, unit=unit, pair=pair, active=active, docked=docked,
            plc=free, marked=product, atp=atp_c, adp=adp_c).named("sdc4_fgfr1_signal"),
    EndothelialUptake(surface=active, internal=internal),
)
# Use the SDC1 encounter and FGFR1 dimer scales. Assume raft-bound
# SDC4 is separate from the ACTN1 patch. Internal holds two each
# of SDC4, FGFR1 and FGF2. Compare ACTN1 capture at fixed SDC4.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
