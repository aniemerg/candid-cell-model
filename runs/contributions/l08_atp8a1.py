"""Q9Y2Q0. Human ATP8A1-CDC50A, PMID 31416931. Borrow POPS
apparent Km 111 µM for the mixed PS pool using an assumed 1 mM/U
assay-equivalent lipid exposure. Membrane mole fractions and enzyme
mass per U are unknown. Do not convert mass-normalized ATPase Vmax.

PMC4365035 connects recycling endosome PS exposure to EHD1 recruitment.
Assign the ATP11B endosomal cohort to this compartment for the pulse.
Compare membrane EHD1 after the same lumenal PS seed with or without
ATP8A1. ATP11B can also supply exposed PS. Count both leaflet stocks
for PS and both locations for EHD1. Each flip yields one ADP and Pi.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_atp11b import exposed_ps, ps
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RecyclingEndosome(Component):
    source = (
        "Borrow ATP11B ATP midpoint 0.73 U and 1/T maximal turnover. "
        "Assume one ATP per PS and buffered water and protons. Leave "
        "PE transport to ATP11B. Approximate reversible EHD1 recruitment "
        "by a nondepleting PS signal with half recruitment rate at 1 U "
        "and 1 T residence. Only track localization over a short pulse, "
        "omitting EHD1 catalysis, fission and protein renewal."
    )
    pump: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    mobile: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    km = parameter(0.111 * U, within=(0.001, 1000))
    turnover = parameter(1 / T, nonnegative=True)
    recruit = parameter(1 / T, nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    flip = cycle(
        rate=turnover * pump * lumen / (km + lumen) * atp / (atp + 0.73 * U),
        per_cycle=[move(1, lumen, exposed), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )
    attach = flow(source=mobile, target=bound, rate=recruit * mobile * exposed / (exposed + 1 * U))
    detach = flow(source=bound, target=mobile, rate=release * bound)


active = cell.stock(cytosol, "endosomal_atp8a1_cdc50a", U)
mobile = cell.stock(cytosol, "mobile_ehd1", U)
bound = cell.stock(cytosol, "recycling_endosome_ehd1", U)
route = RecyclingEndosome(pump=active, lumen=ps, exposed=exposed_ps, atp=atp_c,
                          adp=adp_c, pi=phosphate_c, mobile=mobile, bound=bound)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0 * U / T, source="Optional pulse of assembled 1:1 complexes."),
    degradation(active, 0.1 / T, source="Borrow ATP11B mean residence of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U, mobile: 1 * U, bound: 0 * U}
