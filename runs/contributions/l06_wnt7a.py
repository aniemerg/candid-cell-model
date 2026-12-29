"""OPR-O00755-O75581. Conditional endothelial WNT7A delivery to
the shared FZD4 and LRP6 pool. Compare Norrin occupancy and LRP6
priming across RECK pulses. One protected WNT7A per RECK. Count
free, inactive, protected, captured and committed ligand. Each
commitment retains FZD4 and LRP6 and releases accessory factors.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_ndp import surface, receptor, client, primed, atp_c, adp_c
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class WntSevenDelivery(Component):
    source = (
        "PMID 30304675, 1:1 RECK protection of active monomer. "
        "Assume one GPR124 and one endothelial FZD4 per delivered "
        "ligand, 1 T free activity lifetime and 2 T RECK residence. "
        "Resolve only cofactor-assisted transfer, pooling signalosome "
        "formation into one T at unit partners. Borrow WNT1 GSK3B "
        "priming and assume accessory reuse after the first transfer."
    )
    ligand: Stock = reads_amount(U)
    inactive: Stock = reads_amount(U)
    reck: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    fzd: Stock = reads_amount(U)
    lrp: Stock = reads_amount(U)
    captured: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    loss = parameter(1 / T, nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * U * T), nonnegative=True)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    inactivate = flow(source=ligand, target=inactive, rate=loss * ligand)
    bind = cycle(rate=association * reck * ligand,
                 per_cycle=[move(1, ligand, protected), spend(1, reck)])
    escape = cycle(rate=release * protected, per_cycle=[move(1, protected, ligand), form(1, reck)])
    assemble = cycle(rate=assembly * protected * fzd * lrp * helper,
                     per_cycle=[move(1, protected, captured), spend(1, fzd), spend(1, lrp), spend(1, helper)])
    prime = cycle(rate=activity * kinase * captured * atp,
                  per_cycle=[move(1, captured, product), move(1, atp, adp), form(1, helper), form(1, reck)],
                  publish_extent=True)


outside, inactive, reck, protected, helper, captured = (
    cell.stock(cytosol, name, U) for name in (
        "external_wnt7a", "inactive_wnt7a", "surface_reck", "reck_wnt7a", "surface_gpr124",
        "reck_wnt7a_gpr124_fzd4_lrp6",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=protected).named("reck_wnt7a_access"),
    WntSevenDelivery(ligand=outside, inactive=inactive, reck=reck, protected=protected, helper=helper,
                     fzd=surface, lrp=receptor, captured=captured, kinase=client,
                     product=primed, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (outside, inactive, reck, protected, helper, captured)}
