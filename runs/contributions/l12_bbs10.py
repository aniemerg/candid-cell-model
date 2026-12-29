"""Q8TAM1, PMC3370246. Human cell association experiments support
substoichiometric BBS10 in formation of a BBS6/BBS12/BBS7/CCT
intermediate. Resolve transient recruitment, then BBS2 capture.
Use a reserved BBS6/BBS12 and compatible CCT set, separate from
intact tubulin-folding rings. Model stabilization only. No measured
ATP stoichiometry assigned to BBS10 or the unresolved CCT subset.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_bbsome import two, pair
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TransientVisit(TransContact):
    source = (
        "Assume one BBS10 encounter per BBS6/12 set with 1 T "
        "capture at 1 U and 2 T mean residence before client loading."
    )


class ChaperoneHandoff(Component):
    source = (
        "Assume one BBS7 per stabilized set. Release BBS10 upon "
        "client loading and collapse remaining chaperone departure "
        "into transfer to one folded BBS2. Borrow the BBSome 1 T "
        "unit encounter scale for both transitions."
    )
    factors: Stock = reads_amount(U)
    ten: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    loading = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    stabilize = cycle(rate=loading * recruited * client,
                      per_cycle=[move(1, client, held), spend(1, recruited), form(1, ten)])
    deliver = cycle(rate=transfer * held * partner,
                    per_cycle=[move(1, held, product), spend(1, partner), form(1, factors)],
                    publish_extent=True)


ten, factors, recruited, client, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_bbs10", "bbs6_bbs12_cct_sets", "bbs10_bbs6_bbs12_cct",
    "unprotected_bbs7", "bbs7_bbs6_bbs12_cct",
))
parts: tuple[Component, ...] = (
    TransientVisit(receptor=ten, sites=factors, occupied=recruited),
    ChaperoneHandoff(factors=factors, ten=ten, recruited=recruited, client=client,
                     held=held, partner=two, product=pair),
    Access(pool=two).named("bbs2_handoff_access"),
    Access(pool=ten).named("bbs10_access"),
    Access(pool=recruited).named("bbs10_visit_access"),
    Access(pool=client).named("unprotected_bbs7_access"),
    synthesis(ten, 0 * U / T, source="Optional BBS10 supply."),
    degradation(ten, 0.05 / T, source="Assume 20 T free factor lifetime."),
    degradation(client, 0.5 / T, source="Assume 2 T unprotected lifetime competing with capture."),
)
# Replace pre-folded BBS7 with client. Compare BBS9 recruitment
# across BBS10 pulses. Count held and each downstream pair in BBS7.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
