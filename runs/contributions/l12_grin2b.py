"""Conditional GluN2B-containing synapse. PMID 24607229, rodent
neurons: CDK5 phosphorylation of GluN2B Ser1116 opposes surface
expression. CDK5R1 supplies p35 in the shared active enzyme.
Represent the net effect as delayed forward delivery, an assumed
location of control. No specific vesicle or channel current implied.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l01_dcx import kinase
from runs.contributions.l08_apba1 import distal as ready
from runs.contributions.l01_step61 import exposed, internal
from runs.contributions.l03_grin1 import outside, glycine, bath, calcium
from runs.contributions.l09_prkacb import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReceptorDelivery(Component):
    source = (
        "Count assembled receptors by one accessible GluN2B tail each, "
        "in l08_apba1 distal cargo. Borrow l01_dcx unit transfer. "
        "Assume marked receptors await effective "
        "phosphatase recovery (mean 4 T) before delivery."
    )
    ready: Stock = reads_amount(U)
    delayed: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(ready, capacity=limit * ready, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.25 / T, nonnegative=True)
    mark = cycle(rate=transfer * enzyme * ready * atp,
                 per_cycle=[move(1, ready, delayed), move(1, atp, adp)], publish_extent=True)
    restore = cycle(rate=recovery * delayed, per_cycle=[move(1, delayed, ready), form(1, pi)])


delayed = cell.stock(cytosol, "nmdar_glun2b_pser1116", U)


class GluN2BGating(Component):
    source = (
        "PMID 24847051, recombinant GluN1/2B. Ser1166 phosphorylation "
        "facilitates gating at unchanged permeability. Assign PKA family "
        "activity to free beta, one effective mark per STEP61-exposed "
        "tetramer in the separate surface pulse. Assume doubled probability "
        "versus l01_step61 at the same ligand occupancy, uptake and voltage. "
        "Lump rapid endosomal dephosphorylation into uptake. Borrow "
        "l09_prkacb transfer and recovery rates."
    )
    channel: Stock = reads_amount(U)
    enhanced: Stock = reads_amount(U)
    endosome: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    internal_ca: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(channel, capacity=limit * channel, grant=proportional)
    partition = share(enhanced, capacity=limit * enhanced, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    uptake = parameter(0.5 / T, nonnegative=True)
    probability = parameter(0.2, within=(0, 1))
    conductance = parameter(0.1 / (U * T), nonnegative=True)
    _both = glu / (glu + 1 * U) * gly / (gly + 1 * U)
    mark = cycle(rate=transfer * enzyme * channel * atp,
                 per_cycle=[move(1, channel, enhanced), move(1, atp, adp)], publish_extent=True)
    erase = cycle(rate=recovery * enhanced, per_cycle=[move(1, enhanced, channel), form(1, pi)])
    remove = cycle(rate=uptake * enhanced, per_cycle=[move(1, enhanced, endosome), form(1, pi)])
    entry = flow(source=external, target=internal_ca,
                 rate=conductance * external * probability * _both * _both * enhanced,
                 publish_total=True)


enhanced = cell.stock(cytosol, "surface_glun12b_pser1166", U)
parts: tuple[Component, ...] = (
    ReceptorDelivery(ready=ready, delayed=delayed, enzyme=kinase,
                     atp=atp_c, adp=adp_c, pi=phosphate_c),
    GluN2BGating(channel=exposed, enhanced=enhanced, endosome=internal, enzyme=active,
                 atp=atp_c, adp=adp_c, pi=phosphate_c, glu=outside, gly=glycine,
                 external=bath, internal_ca=calcium),
)
# Include delayed in distal cargo and enhanced in the STEP61 receptor count.
# Compare DLG4 capture under CDK5 and calcium entry under PKA separately.
start: dict[Stock, Quantity] = {delayed: 0 * U, enhanced: 0 * U}
