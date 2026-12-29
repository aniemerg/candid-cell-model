"""Conditional hepatic GABA partition between matrix and lysosome.

Q8TBB6 RHEA:35035. PMID 36640347 reports lysosomal GABA
accumulation and reduced hepatic mTORC2 activity in mouse studies.
Extrapolate to a human carrier pulse. Compare ABAT transfer and
AKT1 Ser473 marking at equal GABA supply. Add lumen to the GABA
balance and inhibited to both mTORC2 component totals in l09_traf2.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l05_ins_eif4b import mtorc2
from runs.contributions.l08_taut import inside
from runs.contributions.l08_zinc import lysosome
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LysosomalGaba(Component):
    source = (
        "Assume inward drive over the pulse. No coupled ion assigned. "
        "Use 1 U half saturation as for TauT and match ABAT transit "
        "in the dilute limit at unit carrier. Treat lumen GABA as "
        "an indirect signal, without ligand binding. Assume 2 T "
        "recovery and equal opposing hazards at 1 U lumen GABA."
    )
    carrier: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    inhibited: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    inhibition = parameter(0.5 / (U * T), nonnegative=True)
    reversal = parameter(0.5 / T, nonnegative=True)
    uptake = flow(source=cyt, target=lumen,
                  rate=turnover * carrier * cyt / (1 * U + cyt), publish_total=True)
    inhibit = flow(source=active, target=inhibited, rate=inhibition * lumen * active)
    recover = flow(source=inhibited, target=active, rate=reversal * inhibited)


active = cell.stock(lysosome, "active_slc7a14", U)
lumen = cell.stock(lysosome, "gaba", U)
inhibited = cell.stock(cytosol, "lysosomal_gaba_inhibited_mtorc2", U)
route = LysosomalGaba(carrier=active, cyt=inside, lumen=lumen, active=mtorc2, inhibited=inhibited)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional hepatic transporter pulse."),
    degradation(active, 0.1 / T, source="Borrow lysosomal SLC12A9 10 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U, lumen: 0 * U, inhibited: 0 * U}
