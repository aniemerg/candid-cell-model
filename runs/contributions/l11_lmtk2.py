"""Optional surface CFTR pulse in an airway epithelial context.

Compare chloride-dependent transport as LMTK2 changes the time CFTR
spends at the surface. Count marked surface and internal channels as
retaining one additional phosphate. Sum bath and cell chloride. No
bicarbonate transport or recycling during this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dab2 import pit
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChannelUptake(Component):
    source = (
        "Q8IWU2 RHEA:17989. PMC4031558 human airway cells LMTK2 "
        "phosphorylation promotes CFTR uptake. PMC3646389 supports "
        "DAB2 participation. Assume marked entry 1/T at unit pits, "
        "twice basal. Assume PKA-primed channels, ATP half-activation "
        "1 U and one ATP per effective burst at maximal 1/T. Treat "
        "passive chloride exchange independently of burst count using "
        "equal volumes and zero voltage, 0.1/T at unit open channel. "
        "Buffer water and share surface substrate above two pools/T."
    )
    kinase: Stock = reads_amount(U)
    pit: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    marked_inside: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    bath: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(surface, capacity=limit * surface, grant=proportional)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    entry = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    _open = (surface + marked) * atp / (1 * U + atp)
    mark = cycle(rate=activity * kinase * atp * surface,
                 per_cycle=[move(1, surface, marked), move(1, atp, adp)], publish_extent=True)
    basal = flow(source=surface, target=inside, rate=entry * pit * surface / 2)
    uptake = flow(source=marked, target=marked_inside, rate=entry * pit * marked, publish_total=True)
    burst = cycle(rate=turnover * _open, per_cycle=[move(1, atp, adp), form(1, pi)], publish_extent=True)
    inward = flow(source=bath, target=cyt, rate=permeability * _open * bath, publish_total=True)
    outward = flow(source=cyt, target=bath, rate=permeability * _open * cyt, publish_total=True)


active = cell.stock(cytosol, "surface_active_lmtk2", U)
surface, marked, inside, marked_inside = (
    cell.stock(cytosol, "cftr_" + label, U) for label in
    ("surface_primed", "surface_lmtk2_mark", "internal", "internal_lmtk2_mark")
)
route = ChannelUptake(kinase=active, pit=pit, surface=surface, marked=marked, inside=inside,
                      marked_inside=marked_inside, atp=atp_c, adp=adp_c, pi=phosphate_c,
                      cyt=chloride_in, bath=chloride_out).named("lmtk2_channeluptake")
supply = synthesis(active, 0 * U / T, source="Optional surface kinase pulse.")
loss = degradation(active, 0.1 / T, source="Illustrative 10 T membrane lifetime.")
parts: tuple[Component, ...] = (route, supply, loss)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, surface, marked, inside, marked_inside)}
