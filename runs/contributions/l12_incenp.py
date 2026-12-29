"""Q9NQS7, Q53HL2. PMID 17956729 resolves the Survivin–Borealin–
INCENP helical bundle. Use a split precursor to the l09_cul9 kit
in a post-envelope-breakdown pulse. The kit is an allotment of
partners for Survivin, not a claim of stable trimer formation.
Assume rapid final localization as in l09_cul9. Exclude Aurora C.

Replace kit preload with separate chains. At fixed INCENP and
Aurora B vary Borealin. Compare Survivin loss to CUL9 and KNL1
marking by the completed CPC. Count one INCENP and Aurora B per
pair and one more chain, CDCA8, per kit and downstream CPC.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l07_esbaf45 import BAF45Binding
from runs.contributions.l09_cul9 import kit
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class PassengerKinase(BAF45Binding):
    source = (
        "PMID 12925766. Assume reversible INCENP binding to Aurora B "
        "at 1/(U T) and 2 T dwell before commitment. No chromosomal "
        "kinase activity contributed by the isolated pair."
    )


class BorealinAllocation(Component):
    source = (
        "Reserve one Borealin per pair before Survivin capture, "
        "matching its 1 T unit encounter. Order illustrative. "
        "Ignore precursor loss over the mitotic assembly window."
    )
    pair: Stock = reads_amount(U)
    borealin: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    allocate = cycle(rate=rate * pair * borealin, publish_extent=True,
                     per_cycle=[move(1, pair, ready), spend(1, borealin)])


scaffold, kinase, borealin, pair = states = tuple(cell.stock(cytosol, name, U) for name in (
    "mitotic_free_incenp", "unassembled_aurkb", "mitotic_free_cdca8", "incenp_aurkb_pair",
))
parts: tuple[Component, ...] = (
    PassengerKinase(scaffold=scaffold, partner=kinase, assembled=pair),
    BorealinAllocation(pair=pair, borealin=borealin, ready=kit),
    Access(pool=pair).named("incenp_aurkb_access"),
    Access(pool=borealin).named("mitotic_free_cdca8_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
