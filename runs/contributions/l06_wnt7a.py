"""OPR-O00755-O75581. Conditional endothelial WNT7A delivery to
the shared FZD4 and LRP6 pool. Compare Norrin occupancy and LRP6
priming across RECK pulses. One protected WNT7A per RECK. Count
free, inactive, protected, captured and committed ligand. Each
commitment retains FZD4 and LRP6 and releases accessory factors.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l06_dvl3 import dvl3
from runs.contributions.l06_cdk14 import axin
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
    # OPR-Q9ULV1-O75581, PMID 18077588. Apply the FZD-Dvl-Axin
    # recruitment mechanism to occupied FZD4, selecting DVL3 as
    # in l09_pdzrn3. Count one of each scaffold until priming,
    # then release for competition with APC and later Axin capture.
    # Compare DVL3 sorting across WNT7A input.
    dvl: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    presented: Stock = reads_amount(U)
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
    recruitment = parameter(1 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=recruitment * captured * dvl * scaffold,
                    per_cycle=[move(1, captured, presented), spend(1, dvl), spend(1, scaffold)])
    detach = cycle(rate=release * presented,
                   per_cycle=[move(1, presented, captured), form(1, dvl), form(1, scaffold)])
    prime = cycle(rate=activity * kinase * presented * atp,
                  per_cycle=[move(1, presented, product), move(1, atp, adp), form(1, helper),
                             form(1, reck), form(1, dvl), form(1, scaffold)], publish_extent=True)


outside, inactive, reck, protected, helper, captured = (
    cell.stock(cytosol, name, U) for name in (
        "external_wnt7a", "inactive_wnt7a", "surface_reck", "reck_wnt7a", "surface_gpr124",
        "reck_wnt7a_gpr124_fzd4_lrp6",
    )
)
presented = cell.stock(cytosol, "wnt7a_fzd4_lrp6_dvl3_axin", U)
parts: tuple[Component, ...] = (
    Access(pool=protected).named("reck_wnt7a_access"),
    # Free RECK is also taken by ADAM10 in l05_reck. One policy, owned here.
    Access(pool=reck).named("l06_surface_reck_access"),
    WntSevenDelivery(ligand=outside, inactive=inactive, reck=reck, protected=protected, helper=helper,
                     dvl=dvl3, scaffold=axin, presented=presented,
                     fzd=surface, lrp=receptor, captured=captured, kinase=client,
                     product=primed, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (outside, inactive, reck, protected, helper, captured, presented)}
