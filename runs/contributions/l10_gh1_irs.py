"""OPM-P01241-P53396. PMID 22570334 mouse preadipocyte GH-sensitive
ACLY phosphorylation motivates an acute optional route through the
existing IRS1, PI3K, AKT and l10_acly_s455 branch. Compare pS455 and
citrate delivery at equal insulin input with and without GH1. Count
one GH1 per bound or active pair. Keep supplied receptor pairs apart
from the premarked SOCS2 client pulse. No chronic response inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_tns2 import bare, marked
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SomatotropinSignal(Component):
    source = (
        "PMID 9624169 GH-dependent IRS1 phosphorylation and PI3K "
        "recruitment via JAK2. Transfer mouse evidence to human IRS1 "
        "docking equivalents. Assume one ligand per GHR dimer with "
        "two associated JAK2, one activating phosphate each in rapid "
        "succession. Borrow l06_igf1r 1/T unit-input hazards and 2 T "
        "preactivation residence. Closed pairs retain ligand and marks "
        "through this initial pulse. No free kinase recruitment."
    )
    ligand: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    irs: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    on_rate = parameter(1 / (U * T), nonnegative=True)
    off_rate = parameter(0.5 / T, nonnegative=True)
    priming = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=on_rate * ligand * pair, per_cycle=[spend(1, ligand), move(1, pair, bound)])
    release = cycle(rate=off_rate * bound, per_cycle=[form(1, ligand), move(1, bound, pair)])
    prime = cycle(rate=priming * bound * atp, per_cycle=[move(1, bound, active), move(2, atp, adp)])
    mark = cycle(rate=transfer * active * irs * atp,
                 per_cycle=[move(1, irs, site), move(1, atp, adp)], publish_extent=True)


gh1, pair, bound, active = states = tuple(cell.stock(cytosol, key, U) for key in (
    "outside_gh1", "ghr_jak2_pair", "gh1_ghr_jak2_pair", "gh1_ghr_active_jak2_pair",
))
parts: tuple[Component, ...] = (
    SomatotropinSignal(ligand=gh1, pair=pair, bound=bound, active=active,
                       irs=bare, site=marked, atp=atp_c, adp=adp_c),
    Access(pool=bound).named("gh1_pair_access"),
    # Owner policy for the ligand, now also drawn by l08_gh1_prlr.
    Access(pool=gh1).named("gh1_ligand_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
