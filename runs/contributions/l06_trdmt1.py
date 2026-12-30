"""For the optional TRDMT1 pulse treat original tRNA-Asp as C38-unmarked.
Vary methylation at fixed donors. Count free and charged carriers of
both forms. Each SAH corresponds to one persistent mark, not one charge.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs import expression_sources
from runs.contributions import l04_dars1 as d
from runs.contributions.l07_kmt2a import sam, sah
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AspCarrierEditing(Component):
    source = (
        "Reactome 99 R-HSA-6782419. PMC4860778 reports four- to fivefold "
        "preference for C38-methylated tRNA-Asp by mouse AspRS. Borrow "
        "the lower ratio for a low-load human comparison, not a human "
        "measurement. Assume 1/T marking at unit enzyme and 4 U SAM with "
        "rapid nuclear exchange. Allow three unit requests/T and retain "
        "existing DARS1 ATP stoichiometry. Ignore other marks."
    )
    enzyme: Stock = reads_amount(U)
    unmodified: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    ceiling = parameter(3 / T, nonnegative=True)
    access = share(unmodified, capacity=ceiling * unmodified, grant=proportional)
    ribosomes = share(waiting, capacity=ceiling * waiting, grant=proportional)
    transfer = parameter(0.25 / (U * U * T), nonnegative=True)
    preference = parameter(4, nonnegative=True)
    methylate = cycle(rate=transfer * enzyme * unmodified * donor,
                      per_cycle=[move(1, unmodified, marked), move(1, donor, spent)], publish_extent=True)
    charge = cycle(rate=preference * d.charging.activity * ligase * amino * marked * atp,
                   per_cycle=[move(1, marked, loaded), spend(1, amino), move(1, atp, amp),
                              form(1, ppi)], publish_extent=True)


active = cell.stock(cytosol, "active_trdmt1", U)
marked = cell.stock(cytosol, "free_trna_asp_m5c38", U)
charged = cell.stock(cytosol, "aspartyl_trna_m5c38", U)
route = AspCarrierEditing(enzyme=active, unmodified=d.free, marked=marked, loaded=charged,
                          donor=sam, spent=sah, ligase=d.active, amino=d.asp,
                          atp=d.atp_c, amp=d.amp, ppi=d.ppi, waiting=d.waiting)
delivery = d.AspDelivery(waiting=d.waiting, loaded=charged, free=marked,
                         downstream=d.engaged).named("asp_m5c38_delivery")
supply = synthesis(active, 0 * U / T, source="Optional active cytosolic enzyme pulse.")
loss = degradation(active, 0.05 / T, source="Borrow DARS1 lifetime 20 T.")
parts: tuple[Component, ...] = (route, delivery, supply, loss)
start: dict[Stock, Quantity] = {active: 0 * U, marked: 0 * U, charged: 0 * U}


# TRDMT1 (UniProt O14717, RHEA:42956) supplies the cytosol pool read by AspCarrierEditing.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# The existing zero supply becomes an empty message cohort.
expression_birth = expression_sources.replace_supply(
    parts, "TRDMT1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
