"""Q13595 and PMID 35669517, HEK293 cells and biochemical
assays. UBE4B tags TRA2A for proteasomal loss. Fig 3 links TRA2A
to greater RSRC2 exon 4 inclusion. Represent a responsive nuclear
pulse. Only uncommitted TRA2A enters tagging. A single donor unit
stands for the disposal chain, with no separate priming required.
Abortive tags and alternate proteases unresolved. Stop at isoform
production without assigning a decay route to the longer RNA.

Compare matched TRA2A and RSRC2 inputs with limiting and unit
nuclear donor for exon inclusion and nuclear proteasome access.
Free, RNA-associated, tagged, engaged and processed equivalents
account for all TRA2A. Each precursor gives one splice product.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions import l04_srrm4 as choice, l09_ube4b as turnover
from runs.contributions.l09_spop import Tagging
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import synthesis


class Rsrc2Choice(choice.NeuralChoice):
    source = "Borrow 1 T factor capture at unit supply and 1 T inclusion or basal skipping from PTBP2."


free, tagged, engaged, products, precursor, bound, long_form, short_form = (
    cell.stock(nucleus, name, U) for name in (
        "available_tra2a", "tagged_tra2a", "proteasome_tra2a", "tra2a_peptides",
        "rsrc2_precursor", "rsrc2_tra2a", "rsrc2_long", "rsrc2_short",
    )
)
parts: tuple[Component, ...] = (
    synthesis(free, 0 * U / T, source="Optional nuclear TRA2A pulse, loss through UBE4B."),
    Access(pool=free).named("tra2a_access"),
    Access(pool=precursor).named("rsrc2_access"),
    Rsrc2Choice(precursor=precursor, factor=free, bound=bound, included=long_form, skipped=short_form),
    # Borrow 1 T unit tagging and the existing nuclear disposal kinetics.
    Tagging(ligase=turnover.active, donor=turnover.nuclear_donor, client=free, tagged=tagged).named("tag_tra2a"),
    turnover.Delivery(extracted=tagged, available=turnover.nuclear_slots, occupied=engaged).named("deliver_tra2a"),
    turnover.Process(bound=engaged, free=turnover.nuclear_slots, products=products).named("process_tra2a"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (
    free, tagged, engaged, products, precursor, bound, long_form, short_form,
)}
