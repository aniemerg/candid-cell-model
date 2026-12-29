"""Optional prometaphase plus-end route after corona recruitment.

Compare SKA capture and unengaged KMN available for MAD1 signaling
with equal lattice input and different VASH2. No additional KMN,
polymer or corona assembled. The same site and KNL1 persist, one
dynactin returns per attachment as in l01_knl. Motor recruitment
for earlier corona assembly stays implicit in that baseline route.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_knl import kmn, attached
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynactin
from runs.contributions.l12_vash2 import lattice, trimmed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CenpeCongression(Component):
    source = (
        "Q02224 PMID 25908662, congression and single motor preference "
        "for detyrosinated tracks. Assume accessible spindle fraction "
        "represented by nascent lattice. Use relative productive weights "
        "1 and 0.5 with 1 U competing track midpoint. Dilute motors, no "
        "lattice depletion. Assume 1/T at unit KMN and saturating tracks "
        "and ATP per motor team, ATP half-scale 1 U. One ATP represents "
        "a productive step enabling attachment, a lower bound on transit "
        "cost. Lump subsequent capture and stripping. Water buffered."
    )
    motor: Stock = reads_amount(U)
    unengaged: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    detyr: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    _tracks = (detyr + 0.5 * tyr) / (1 * U + detyr + tyr)
    advance = cycle(rate=rate * motor * unengaged * _tracks * atp / (1 * U + atp),
                    per_cycle=[move(1, unengaged, engaged), form(1, scaffold),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


motor = cell.stock(cytosol, "active_cenpe_teams", U)
parts: tuple[Component, ...] = (
    CenpeCongression(motor=motor, unengaged=kmn, engaged=attached, scaffold=dynactin,
                     tyr=lattice, detyr=trimmed, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Access(pool=kmn).named("kmn_corona_access"),
    synthesis(motor, 0 * U / T, source="Optional prometaphase motor team availability."),
    degradation(motor, 0.05 / T, source="Assume 20 T active lifetime across attachment pulse."),
)
start: dict[Stock, Quantity] = {motor: 0 * U}
