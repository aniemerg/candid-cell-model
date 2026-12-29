"""P60006. PMID 23007861 human APC/C-MCC turnover. Distinguish
both CDC20 copies. Commit only checkpoint CDC20 to disposal while
the coactivator stays with released APC/C. Retain closed MAD2 on
tagged CDC20 until p31/TRIP13 opening. This order is assumed.
Compare securin tagging and CDC20 peptide production at fixed pairs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_mad2l1 import held, partners, active
from runs.contributions.l08_mad2l1bp import Mad2Opening, p31, motor, substrate, atp_c, adp_c, phosphate_c
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_securin import donor
from runs.contributions.l09_turnover import Access, Process, free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CheckpointTurnover(Component):
    source = (
        "Use ANAPC15 competence as a fixed fraction of existing "
        "assembled APC/C, assuming complete incorporation by default. "
        "Set zero for deficient complexes. Pool tagging and release "
        "in 1 T at unit donor like securin. Return intact BUBR1-BUB3."
    )
    complexed: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    competent = parameter(1, within=(0, 1))
    transfer = parameter(1 / (U * T), nonnegative=True)
    tag = cycle(rate=competent * transfer * complexed * donor,
                per_cycle=[move(1, complexed, released), spend(1, donor),
                           form(1, partners), form(1, tagged)], publish_extent=True)


class TaggedOpening(Mad2Opening):
    source = (
        "Assume ubiquitin leaves p31 recognition intact. Borrow soluble "
        "MAD2 opening rates and one ATP budget unit per TRIP13 reset."
    )


pair, captured, tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "mad2_tagged_cdc20", "p31_mad2_tagged_cdc20", "tagged_checkpoint_cdc20",
        "proteasome_checkpoint_cdc20", "checkpoint_cdc20_peptide_equivalents",
    )
)
parts: tuple[Component, ...] = (
    CheckpointTurnover(complexed=held, donor=donor, released=active, partners=partners, tagged=pair),
    Access(pool=p31).named("anapc15_p31_access"),
    TaggedOpening(adapter=p31, closed=pair, bound=captured, motor=motor,
                  opened=substrate, free=tagged, atp=atp_c, adp=adp_c, pi=phosphate_c),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_checkpoint_cdc20"),
    Process(bound=busy, free=free, products=products).named("process_checkpoint_cdc20"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (pair, captured, tagged, busy, products)}
