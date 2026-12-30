"""Conditional epithelial CFTR cohort. Vary DNAJA1 at fixed immature
channel and compare HSPA8 availability for CMA and surface chloride
exchange. Count CFTR through capture, folding, transit, priming and
l11_lmtk2 surface/internal pools. Each occupied state holds one HSPA8
and DNAJA1. Count one ATP per effective folding cycle and priming mark.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l11_copii as coat
from runs.contributions.l02_lamp2a import hspa8
from runs.contributions.l09_prkacb import active
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_lmtk2 import surface
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ChannelFolding(Component):
    source = (
        "P31689 and PMID 10075921, Hdj2/Hsc70 association with immature "
        "ER CFTR. Assume soluble HSPA8 accessible at ER, one productive "
        "encounter with other folding partners permissive. Borrow 1 T "
        "capture and ATP-driven release at unit inputs from chaperone "
        "cycling scale. Assume PKA beta supplies one effective priming "
        "mark at unit transfer rate for l11_lmtk2. Omit failed folding."
    )
    cofactor: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    folded: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(cofactor, capacity=limit * cofactor, grant=proportional)
    association = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=association * cofactor * chaperone * client,
                 per_cycle=[move(1, client, occupied), spend(1, cofactor), spend(1, chaperone)])
    fold = cycle(rate=release * occupied * atp,
                 per_cycle=[move(1, occupied, folded), form(1, cofactor), form(1, chaperone),
                            move(1, atp, adp), form(1, pi)], publish_extent=True)
    prime = cycle(rate=transfer * kinase * arrived * atp,
                  per_cycle=[move(1, arrived, primed), move(1, atp, adp)], publish_extent=True)


cofactor = cell.stock(cytosol, "er_available_dnaja1", U)
client, occupied, folded, loaded, outbound, golgi, arrived = cohort = tuple(
    cell.stock(cytosol, "cftr_" + label, U) for label in (
        "er_immature", "dnaja1_hspa8", "er_folded", "copii", "outbound", "golgi", "surface_unprimed",
    )
)
class SharedDraw(Component):
    source = (
        "Default added so competing draws on one pool have a published split: "
        "proportional grants under two pool turnovers per T. Illustrative "
        "and replaceable. It binds only when combined demand exceeds it."
    )
    pool: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(pool, capacity=ceiling * pool, grant=proportional)


parts: tuple[Component, ...] = (
    ChannelFolding(cofactor=cofactor, chaperone=hspa8, client=client, occupied=occupied,
                   folded=folded, kinase=active, arrived=arrived, primed=surface,
                   atp=atp_c, adp=adp_c, pi=phosphate_c),
    coat.Budding(cargo=folded, capacity=coat.free, loaded=loaded,
                 outbound=outbound, arrived=golgi).named("cftr_export"),
    coat.SurfaceDelivery(arrived=golgi, exposed=arrived).named("cftr_delivery"),
    synthesis(cofactor, 0 * U / T, source="Optional ER-associated DNAJA1 supply."),
    degradation(cofactor, 0.05 / T, source="Borrow free HSPA8 lifetime."),
    SharedDraw(pool=arrived).named("cytosol_cftr_surface_unprimed_shared_draw"),
    # The immature pool is now spent by chaperone capture above and by
    # commitment to ERAD in l08_cftr_erad, the failed folding this module
    # leaves out, so the two draws need one published split. Declared
    # here with the stock; no import of that module is added.
    SharedDraw(pool=client).named("cytosol_cftr_er_immature_shared_draw"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cofactor, *cohort)}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_dnaja1 = measured_lifetime("DNAJA1", cofactor)
parts = life_dnaja1.renew(parts)
start.update(life_dnaja1.start)
