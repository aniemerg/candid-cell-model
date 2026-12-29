"""OmniPath Q8TAS1/Q9BSJ6, PMID 23419774. CATS binds KIS
and is a direct Ser131 substrate. Reporter repression was
independent of Ser131 phosphorylation. Model transient occupation
of catalytic sites only. No inference on transcription or mitosis.

At fixed nuclear UHMK1 and SF1 vary the unmodified fraction of
a closed PIMREG cohort. Compare p27 export and SF1 marking.
Only bare Ser131 can enter another productive encounter. Return
the kinase on transfer, releasing one ADP and retaining one
phosphate per marked product. Include complex in both totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l08_uhmk1 as k
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class CatsPhosphorylation(Component):
    source = (
        "Assume mutually exclusive catalytic occupancy and immediate "
        "product release, ignoring possible noncatalytic contacts. "
        "At 1 U ATP, 2/(U T) capture with equal 1/T dissociation and "
        "transfer matches dilute p27 marking. No reset or substrate "
        "turnover during this short nuclear pulse. Bound sites "
        "unavailable to free kinase loss and export."
    )
    enzyme: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    encounter = parameter(2 / (U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    bind = cycle(rate=encounter * enzyme * bare, per_cycle=[move(1, bare, held), spend(1, enzyme)])
    off = cycle(rate=escape * held, per_cycle=[move(1, held, bare), form(1, enzyme)])
    mark = cycle(rate=transfer * held * atp,
                 per_cycle=[move(1, held, marked), form(1, enzyme), move(1, atp, adp)], publish_extent=True)


bare, held, marked = (cell.stock(nucleus, name, U) for name in ("pimreg", "uhmk1_pimreg", "pimreg_ps131"))
parts: tuple[Component, ...] = (
    CatsPhosphorylation(enzyme=k.enzyme, bare=bare, held=held, marked=marked, atp=k.atp_c, adp=k.adp_c),
    Access(pool=held).named("uhmk1_pimreg_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bare, held, marked)}
