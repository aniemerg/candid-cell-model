"""A Src-dependent CRK sink in an EFS-positive adhesion pulse.

O43281. PMID 11984006 reports Src-dependent Crk recruitment to
Sin/Efs in a neuronal system. Extrapolate to an accessible EFS
cohort near the MET-responsive FAK/Src units from l12_met_pxn.
Vary EFS with fixed mobile CRK and compare paxillin and BCAR1
occupancy. Count one CRK set in each occupied scaffold and one
retained ATP-derived phosphate per modified EFS. Stop before
dephosphorylation or downstream effector activation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cas import crk
from runs.contributions.l12_met_pxn import enzyme, marked, reaction, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SinDocking(Component):
    source = (
        "One effective phosphotyrosine and one CRK binding set per "
        "Sin. Borrow the MET relay under dilute conditions without "
        "requiring MET as the physiological Src trigger. Match 1 T "
        "unit recruitment and 2 T CRK residence at paxillin."
    )
    kinase: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    bind = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    mark = cycle(rate=reaction.activity * kinase * atp * client * receptor / (reaction.half + receptor),
                 per_cycle=[move(1, client, primed), move(1, atp, adp)])
    dock = cycle(rate=bind * primed * adaptor,
                 per_cycle=[move(1, primed, occupied), spend(1, adaptor)], publish_extent=True)
    release = cycle(rate=off * occupied,
                    per_cycle=[move(1, occupied, primed), form(1, adaptor)])


client, primed, occupied = (cell.stock(cytosol, name, U) for name in
                            ("available_efs", "phosphotyrosine_efs", "phospho_efs_crk"))
parts: tuple[Component, ...] = (
    SinDocking(kinase=enzyme, receptor=marked, client=client, primed=primed,
               adaptor=crk, occupied=occupied, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {client: 0 * U, primed: 0 * U, occupied: 0 * U}
