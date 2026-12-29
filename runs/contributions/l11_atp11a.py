"""Additional surface aminophospholipid pulse.

Track PE on both leaflets. More outer PE can reduce PS delivery to
the inner PM stock available for ORP exchange. Each completion also
changes the same ATP supply used by ATP8B2. Leaflet amounts are
cytosol-indexed, following the existing surface lipid convention.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l05_orp6 import pm_ps
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class AminophospholipidFlip(Component):
    source = (
        "R03 P98196 rows 356350-2 (IDA), 356384 (EXP). PMID 25315773 "
        "and 26567335 support inward PE and PS transfer by human ATP11A "
        "in cell assays. Assume one active CDC50A-associated unit, "
        "permissive calcium, one ATP per flip and identical access scales "
        "of 1 U for both lipids. At unit ATP choose a synthetic combined "
        "saturation limit of 1/T per transporter. Water and protons implicit."
    )
    carrier: Stock = reads_amount(U)
    outer_pe: Stock = reads_amount(U)
    inner_pe: Stock = reads_amount(U)
    outer_ps: Stock = reads_amount(U)
    inner_ps: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    _rate = activity * carrier * atp / (outer_pe + outer_ps + 1 * U)
    pe = cycle(
        rate=_rate * outer_pe,
        per_cycle=[move(1, outer_pe, inner_pe), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )
    ps = cycle(
        rate=_rate * outer_ps,
        per_cycle=[move(1, outer_ps, inner_ps), move(1, atp, adp), form(1, pi)], publish_extent=True,
    )


active = cell.stock(cytosol, "surface_atp11a_cdc50a", U)
outer_pe = cell.stock(cytosol, "outer_pe", U)
inner_pe = cell.stock(cytosol, "inner_pe", U)
outer_ps = cell.stock(cytosol, "outer_ps", U)
transport = AminophospholipidFlip(
    carrier=active, outer_pe=outer_pe, inner_pe=inner_pe, outer_ps=outer_ps, inner_ps=pm_ps,
    atp=atp_c, adp=adp_c, pi=phosphate_c,
)
supply = synthesis(active, 0.1 * U / T, source="Assume balanced surface insertion of mature complexes.")
loss = degradation(active, 0.1 / T, source="Borrow 10 T lifetime of the sodium pump.")
# One policy for the outer PE leaflet, spent by the flippase here and by
# surface sPLA2 hydrolysis (l06_spla2_pe).
parts: tuple[Component, ...] = (
    transport, supply, loss, Access(pool=outer_pe).named("outer_pe_access"),
)
start: dict[Stock, Quantity] = {active: 1 * U, outer_pe: 0 * U, inner_pe: 0 * U, outer_ps: 0 * U}
