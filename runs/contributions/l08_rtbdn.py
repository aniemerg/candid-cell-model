"""Retinal-interface pulse. Q9BSG5 rows 875920 and 880119 are IBA.

doi:10.1096/fj.202601497RR places secreted retbindin at the outer retinal
interface. Treat it as a reversible extracellular buffer, without direct
transport or obligate handoff. Assume an RFVT2-bearing recipient membrane.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class FlavinPulse(Component):
    source = (
        "doi:10.1038/s41467-025-59255-7 Fig 1, pH-insensitive human RFVT2 "
        "uptake in HEK293T cells. Assume inward pulse with no ion coupling. "
        "PII S1347436716301069, inner retinal barrier model TR-iBRB2 Km "
        "113 nM. Use 1 U in the fixed bath as that half-response scale only, "
        "not a measured outer retinal affinity. RFK EC 2.7.1.26 uses ATP."
    )
    buffer: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    fmn: Stock = reads_amount(U)
    # Assumed one-site binding at unit input twice as fast as uptake.
    # Slower dissociation permits a delayed supply. Mg is buffered.
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.25 / T, nonnegative=True)
    transport = parameter(1 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    capture = cycle(rate=binding * buffer * outside,
                    per_cycle=[spend(1, buffer), spend(1, outside), form(1, bound)])
    free = cycle(rate=release * bound,
                 per_cycle=[spend(1, bound), form(1, buffer), form(1, outside)])
    enter = flow(source=outside, target=inside, rate=transport * surface * outside / (outside + 1 * U))
    phosphorylate = cycle(rate=activity * kinase * atp * inside,
                          per_cycle=[move(1, atp, adp), move(1, inside, fmn)], publish_extent=True)


# External labels follow the existing cytosolic bath convention.
rtbdn = cell.stock(cytosol, "external_rtbdn", U)
bound = cell.stock(cytosol, "external_rtbdn_riboflavin", U)
outside = cell.stock(cytosol, "riboflavin_outside", U)
inside = cell.stock(cytosol, "riboflavin", U)
rfvt2 = cell.stock(cytosol, "surface_rfvt2", U)
rfk = cell.stock(cytosol, "active_rfk", U)
fmn = cell.stock(cytosol, "free_fmn", U)
pulse = FlavinPulse(buffer=rtbdn, bound=bound, outside=outside, surface=rfvt2,
                    inside=inside, kinase=rfk, atp=atp_c, adp=adp_c, fmn=fmn)
parts: tuple[Component, ...] = (pulse, *(
    process for protein in (rfvt2, rfk) for process in (
        synthesis(protein, 0.1 * U / T, source="Illustrative balanced delivery at 1 U."),
        degradation(protein, 0.1 / T, source="Assume 10 T lifetime as for TauT."),
    )
))
# Add 1 U bath riboflavin with or without 1 U stable external RTBDN.
# Count outside + bound + inside + FMN. Shared ATP also feeds other demands.
start: dict[Stock, Quantity] = {
    rtbdn: 0 * U, bound: 0 * U, outside: 0 * U, inside: 0 * U, rfvt2: 1 * U, rfk: 1 * U, fmn: 0 * U,
}
