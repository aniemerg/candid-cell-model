"""P13535. Conditional perinatal skeletal cohort with fast
troponin. PMID 17041932 is genetic evidence, providing no kinetic
constant. Borrow the skeletal motor cycle topology of PMC6768639.
Supply mature head equivalents including light chains in place of
generic fast heads. Compare local CKM recharge and retained ADP
at matched MYH8 and varying TNNT3. One ATP becomes bound ADP
and Pi, with Pi released on productive thin-filament encounter.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_myom1 import local_atp, local_adp
from runs.contributions.l01_tnnt3 import opened
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class PerinatalHead(Component):
    source = (
        "Assume ATP capture and rapid hydrolysis at 1/(U T) as "
        "for fast myosin, buffered water and protons. Assume 1/T "
        "Pi release at unit permissive thin units and 1 T ADP "
        "residence. Use dilute heads without appreciable occlusion "
        "of open sites. Neglect basal Pi release in the short pulse."
    )
    head: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(1 / (U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    load = cycle(rate=capture * head * atp,
                 per_cycle=[move(1, head, primed), spend(1, atp)])
    stroke = cycle(rate=turnover * primed * actin,
                   per_cycle=[move(1, primed, spent), form(1, pi)], publish_extent=True)
    release = cycle(rate=off * spent, per_cycle=[move(1, spent, head), form(1, adp)])


head, primed, spent = states = tuple(cell.stock(cytosol, name, U) for name in (
    "perinatal_myh8_head", "myh8_adp_pi", "myh8_adp",
))
parts: tuple[Component, ...] = (
    PerinatalHead(head=head, primed=primed, spent=spent, actin=opened,
                  atp=local_atp, adp=local_adp, pi=phosphate_c),
    Access(pool=head).named("myh8_free_access"),
    synthesis(head, 0 * U / T, source="Optional mature perinatal input."),
    degradation(head, 0.01 / T, source="Borrow free skeletal head lifetime of 100 T."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
