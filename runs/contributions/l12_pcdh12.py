"""PMID 21402705, human PCDH12 processing in cellular assays.
Select an endothelial surface pulse. Compare Notch1 shedding
and proteasome availability across PCDH12 inputs at equal ADAM10.
Each ADAM10 encounter contains one full receptor. After cleavage
count ectodomains separately from the matching C-terminal cohort
in stub, released, processing and peptide states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l12_cdh1_cleavage import adam10, enzyme
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProtocadherinCut(Component):
    source = (
        "Borrow 1/(U T) ADAM10 encounter and gamma-secretase "
        "cleavage from CDH1. Assume 1/T productive cut and 0.5/T "
        "abort. Lump cytosolic recognition into proteasome capture "
        "without assigning a ubiquitin ligase."
    )
    intact: Stock = reads_amount(U)
    protease: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    external: Stock = reads_amount(U)
    stub: Stock = reads_amount(U)
    secretase: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    cut = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=on * intact * protease, per_cycle=[move(1, intact, held), spend(1, protease)])
    escape = cycle(rate=off * held, per_cycle=[move(1, held, intact), form(1, protease)])
    shed = cycle(rate=cut * held, per_cycle=[move(1, held, stub), form(1, external), form(1, protease)],
                 publish_extent=True)
    release = cycle(rate=on * secretase * stub, per_cycle=[move(1, stub, released), form(1, remnant)])


surface, held, ecto, stub, tail, remnant, occupied, products = states = tuple(
    cell.stock(cytosol, "pcdh12_" + key, U) for key in
    ("surface", "adam10", "external", "stub", "cytosolic_tail", "remnant", "proteasome", "tail_peptides")
)
parts: tuple[Component, ...] = (
    Access(pool=held).named("pcdh12_adam10_access"),
    ProtocadherinCut(intact=surface, protease=adam10, held=held, external=ecto, stub=stub,
                     secretase=enzyme, released=tail, remnant=remnant),
    Delivery(extracted=tail, available=free, occupied=occupied).named("deliver_pcdh12_tail"),
    Process(bound=occupied, free=free, products=products).named("process_pcdh12_tail"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
