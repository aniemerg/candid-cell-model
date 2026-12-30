"""R-HSA-1980233. Couple type I 4-Hyp formation to adjacent 3-Hyp.

Q32P28 RHEA:22872, PMIDs 15044469 and 39245686. Use ER P3H1
isoform 1 in CRTAP/PPIB ternary units independent of higher-order
association. Both type I and II P4H tetramers now supply the same
4-Hyp cohort from TENT5A-derived chain sets. Model one X-position
proline per set beside the already modified Y-position proline.
Transfer this order to a selected type I site without requiring
3-Hyp for eventual export. PPIB isomerization remains implicit.

R-HSA-1981104. Send both outcomes through the helical lysine window
before telopeptide processing. PMC7887705 supports lysine modification
before triple helix completion. The relative order of these selected
proline and lysine windows is illustrative. Exiting the proline window
does not imply a mature helix. Count the same chain set from TENT5A
through LH1, optional sugar additions, FKBP65 and extracellular LOX.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    proportional, reads_amount, share, spend,
)
from runs.contributions.l02_plod1 import early as helical_lys
from runs.contributions.l03_bbox1 import gas, keto, succinate
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_maoa import oxygen
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TypeOne3Hydroxylation(Component):
    source = (
        "Borrow P3H2 iron and ascorbate maintenance and rapid ER "
        "exchange. Resolve a 1 T encounter at unit inputs and 1 T "
        "complex lifetime at unit cosubstrates with equal release and "
        "turnover hazards. Match P3H2 0.5/T folding escape. Only "
        "occupied chains wait for release. Allow unit capture plus loss."
    )
    enzyme: Stock = reads_amount(U)
    nascent: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    post: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    oxygen: Stock = reads_amount(U)
    acid: Stock = reads_amount(U)
    gas: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    catalytic = parameter(0.5 / (U * U * T), nonnegative=True)
    # R-HSA-8948226. Assume 0.5 T bound residence after oxidation.
    dissociation = parameter(2 / T, nonnegative=True)
    folding = parameter(0.5 / T, nonnegative=True)
    limit = parameter(2 / T, nonnegative=True)
    free_access = share(enzyme, capacity=limit * enzyme, grant=proportional)
    chain_access = share(nascent, capacity=limit * nascent, grant=proportional)
    held_access = share(held, capacity=limit * held, grant=proportional)
    bind = cycle(rate=capture * enzyme * nascent,
                 per_cycle=[move(1, nascent, held), spend(1, enzyme)])
    release = cycle(rate=off * held, per_cycle=[move(1, held, nascent), form(1, enzyme)])
    hydroxylate = cycle(rate=catalytic * held * donor * oxygen,
                        per_cycle=[move(1, held, post), spend(1, oxygen),
                                   move(1, donor, acid), form(1, gas)], publish_extent=True)
    separate = cycle(rate=dissociation * post,
                     per_cycle=[move(1, post, modified), form(1, enzyme)], publish_extent=True)
    bypass = flow(source=nascent, target=mature, rate=folding * nascent)
    complete = flow(source=modified, target=mature, rate=folding * modified, publish_total=True)


class CrtapAssembly(Component):
    source = (
        "PMIDs 19846465 and 39245686. Model mutual stabilization "
        "in human ER by protecting a P3H1:CRTAP pair from orphan "
        "turnover. Assume PPIB recruitment next. Use 1/(U T) "
        "encounters and one of each per active catalytic unit."
    )
    enzyme: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    isomerase: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    finish = parameter(1 / (U * T), nonnegative=True)
    protect = cycle(rate=capture * enzyme * partner,
                    per_cycle=[move(1, enzyme, pair), spend(1, partner)])
    recruit = cycle(rate=finish * pair * isomerase,
                    per_cycle=[move(1, pair, assembled), spend(1, isomerase)], publish_extent=True)


# Preserve 0.05 U/T assembly at the assumed resting amounts.
# 0.25 U P3H1 x 0.20 U CRTAP and 0.20 U pair x 0.25 U PPIB.
# Include held and post complexes in all three subunit balances.
p3h1, crtap, pair, ppib = tuple(cell.stock(cytosol, name, U) for name in (
    "er_free_p3h1_isoform1", "er_free_crtap", "er_p3h1_crtap", "er_free_ppib",
))
active = cell.stock(cytosol, "er_p3h1_crtap_ppib", U)
early = cell.stock(cytosol, "procollagen_i_p3h1_accessible", U)
held = cell.stock(cytosol, "procollagen_i_4hyp_p3h1_crtap_ppib", U)
post = cell.stock(cytosol, "procollagen_i_3_4hyp_p3h1_crtap_ppib", U)
modified = cell.stock(cytosol, "procollagen_i_3hydroxyproline", U)
route = TypeOne3Hydroxylation(enzyme=active, nascent=early, held=held, post=post, modified=modified,
                              mature=helical_lys, donor=keto, oxygen=oxygen, acid=succinate, gas=gas)
parts: tuple[Component, ...] = (
    route,
    CrtapAssembly(enzyme=p3h1, partner=crtap, pair=pair, isomerase=ppib, assembled=active),
    *(part for name, subunit, rate in (("p3h1", p3h1, 0.10), ("crtap", crtap, 0.09),
                                      ("ppib", ppib, 0.0625)) for part in (
        Access(pool=subunit).named(name + "_assembly_access"),
        synthesis(subunit, rate * U / T, source="Assume ER supply balances capture and free loss."),
        degradation(subunit, (0.05 if subunit is ppib else 0.2) / T,
                    source="Assume 5 T orphan lifetime, 20 T for free PPIB and assembled complex."),
    )),
    degradation(active, 0.05 / T, source="Borrow P3H2 20 T lifetime while free."),
)
# Compare LH1 and FKBP10 arrival at fixed P4HA precursor and varying
# P3H1. Count held and post in both enzyme and chain totals. Completion via
# both hydroxylations uses two oxygen and two 2-oxoglutarate per set.
start: dict[Stock, Quantity] = {
    p3h1: 0.25 * U, crtap: 0.2 * U, pair: 0.2 * U, ppib: 0.25 * U,
    active: 1 * U, early: 0 * U, held: 0 * U, post: 0 * U, modified: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_crtap = measured_lifetime("CRTAP", crtap)
parts = life_crtap.renew(parts)
start.update(life_crtap.start)
