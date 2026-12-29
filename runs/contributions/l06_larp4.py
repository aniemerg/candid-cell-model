"""At fixed initial RPS26 message compare active message lifetime
and RIOK1 cleavage with and without LARP4. Count bound templates among
active messages. Both states feed a single RPS26 completion reaction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions import l06_rps26 as rp, translation as tr
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TailProtection(Component):
    source = (
        "Q71RC2 and PMID 28895529 support PABP-dependent protection "
        "of ribosomal protein mRNA tails. Select RPS26 illustratively "
        "without asserting target specificity. Assume one LARP4 per "
        "PABP-coated message, 1 T unit-input capture and 2 T residence. "
        "Approximate protection by allowing shortening only after "
        "dissociation. Keep cap accessibility and translation rates equal."
    )
    message: Stock = reads_amount(U)
    protein: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    capture = cycle(rate=binding * message * protein,
                    per_cycle=[move(1, message, protected), spend(1, protein)])
    detach = cycle(rate=release * protected,
                   per_cycle=[move(1, protected, message), form(1, protein)])
    initiate = flow(source=free, target=engaged, rate=rp.translate.loading * protected * free,
                    publish_total=True)


protein, protected, inactive = (
    cell.stock(cytosol, name, U) for name in ("free_larp4", "larp4_pabp_rps26_mrna", "inactive_rps26_mrna")
)
route = TailProtection(message=rp.message, protein=protein, protected=protected,
                       free=tr.free, engaged=rp.engaged)
decay = tr.MessageDecay(message=rp.message, inactive=inactive).named("rps26_decay")
parts: tuple[Component, ...] = (route, decay, Access(pool=rp.message).named("rps26_message_access"))
start: dict[Stock, Quantity] = {protein: 0 * U, protected: 0 * U, inactive: 0 * U}
