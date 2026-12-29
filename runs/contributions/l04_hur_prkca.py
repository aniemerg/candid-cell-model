"""R-HSA-450550. PMID 17392515, PKC alpha and HuR in mesangial
cells. Represent an optional nuclear calcium/DAG-activated kinase
pulse. The two-serine stoichiometry follows Reactome. Borrow enhanced
cytosolic delivery for FOS as a hypothesis, with twofold longer RNA
residence before export. This magnitude and the timing of phosphate
loss are assumed. Pool rapid dephosphorylation with export commitment
to reuse the ordinary cytosolic HuR cargo. Each modified or occupied
HuR unit retains two phosphates until that step. No new HuR supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_fos_cpsf3 as processing, l04_hur_fos as hur
from runs.contributions import l08_cby1 as pore, l10_exchange as energy, l10_nak as ions
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class HuRModification(Component):
    source = (
        "Assume rapid second phosphorylation after a 1 T encounter "
        "at unit kinase and ATP. Borrow ordinary HuR binding and export "
        "rates. Rapid nuclear exchange, buffered phosphatase activity."
    )
    kinase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    export_rate = parameter(1 / (U * U * U * T), nonnegative=True)
    modify = cycle(rate=activity * kinase * free * atp,
                   per_cycle=[move(1, free, modified), move(2, atp, adp)])
    bind = cycle(rate=association * modified * message,
                 per_cycle=[move(1, message, bound), spend(1, modified)])
    detach = cycle(rate=release * bound, per_cycle=[move(1, bound, message), form(1, modified)])
    export = cycle(
        rate=export_rate * bound * adaptor * receptor * ran,
        per_cycle=[move(1, bound, arrived), spend(1, adaptor), spend(1, receptor),
                   spend(1, ran), form(2, phosphate)], publish_extent=True,
    )


active = cell.stock(nucleus, "active_prkca", U)
modified = cell.stock(nucleus, "elavl1_ps158_ps221", U)
bound = cell.stock(nucleus, "elavl1_ps158_ps221_fos", U)
parts: tuple[Component, ...] = (
    Access(pool=hur.nuclear).named("free_nuclear_hur_access"),
    Access(pool=hur.adaptor).named("anp32a_access"),
    Access(pool=bound).named("phosphorylated_hur_fos_access"),
    HuRModification(kinase=active, free=hur.nuclear, modified=modified, message=processing.ready,
                    bound=bound, adaptor=hur.adaptor, receptor=pore.xpo1, ran=pore.ran_gtp,
                    arrived=hur.arrived, atp=energy.atp_c, adp=energy.adp_c, phosphate=ions.phosphate_c),
    synthesis(active, 0 * U / T, source="No sustained activation assumed."),
    degradation(active, 0.1 / T, source="Borrow 10 T lifetime from active HIPK3."),
)
start: dict[Stock, Quantity] = {active: 0 * U, modified: 0 * U, bound: 0 * U}
