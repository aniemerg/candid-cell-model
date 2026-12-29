"""Optional G2/M kinase pulse. Compare CDK16 recruitment and WNT3A
retention at equal cyclin Y input. Count every primed, doubly marked
and scaffold-bound complex in surface LRP6 totals. After priming,
use separate WNT1 and WNT3A priming extents for ligand accounting.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l04_ccny import cyclin
from runs.contributions.l03_lgr6 import engaged
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class LrpPriming(Component):
    source = (
        "doi:10.1016/j.devcel.2009.11.006 cell cycle control of LRP6 phosphorylation by "
        "cyclin Y with CDK14. Restrict to occupied surface complexes, "
        "assuming membrane access of fresh cyclin. doi:10.1038/nature04185 "
        "supports dual phosphorylation and Axin binding. Assume CDK14 "
        "substitutes for the first kinase on one motif, followed by CK1. "
        "Retain modified complexes through this short recruitment pulse. "
        "Assume 1/T unit hazards, 2/T access, 2 T kinase complex residence."
    )
    cyclin: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    ck1: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    axin: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(cyclin, capacity=ceiling * cyclin, grant=proportional)
    kinases = share(free, capacity=ceiling * free, grant=proportional)
    binding = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    assemble = cycle(rate=binding * cyclin * free, per_cycle=[spend(1, cyclin), move(1, free, active)])
    detach = cycle(rate=off * active, per_cycle=[form(1, cyclin), move(1, active, free)])
    prime = cycle(rate=activity * active * receptor * atp,
                  per_cycle=[move(1, receptor, primed), move(1, atp, adp)], publish_extent=True)
    recruit = cycle(rate=binding * double * axin,
                    per_cycle=[move(1, double, retained), spend(1, axin)], publish_extent=True)


free, active, primed, ck1, double, axin, retained = (
    cell.stock(cytosol, n, U) for n in (
        "free_cdk14", "ccny_cdk14", "wnt_lrp6_primed", "surface_active_csnk1g1",
        "wnt_lrp6_dual", "mobile_axin", "wnt_lrp6_axin",
    )
)
docked = cell.stock(cytosol, "wnt_lrp6_primed_csnk1g1", U)
parts: tuple[Component, ...] = (
    LrpPriming(cyclin=cyclin, free=free, active=active, receptor=engaged, primed=primed, ck1=ck1, docked=docked,
               double=double, axin=axin, retained=retained, atp=atp_c, adp=adp_c),
    # Dissociation here and self-marking of cyclin Y in l09_ccny_degron both draw on the pair.
    Access(pool=active).named("ccny_cdk14_access"),
    # Mobile AXIN is spent here, by the AMER1 recruitment of l06_amer1 and by
    # the destruction complex of l12_apc_axin, and held by l09_axin1, so the
    # owner's file carries its one sharing policy. Supply of the pool is owned
    # by l09_axin1_expression (R-HSA-5251555).
    Access(pool=axin).named("mobile_axin_access"),
    synthesis(free, 0 * U / T, source="Conditional G2/M pulse only."),
    synthesis(ck1, 0.1 * U / T, source="Assume unit membrane CK1 steady pool."),
    *(degradation(s, 0.1 / T, source="Borrow CDK16 10 T free lifetime.") for s in (free, ck1)),
)
start: dict[Stock, Quantity] = {
    free: 0 * U, active: 0 * U, primed: 0 * U, ck1: 1 * U, double: 0 * U,
    docked: 0 * U, axin: 1 * U, retained: 0 * U,
}
