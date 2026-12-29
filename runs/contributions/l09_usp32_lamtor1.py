"""UPF-Q8NFA0-Q6IAA8. USP32 clears ubiquitin from LAMTOR1 and keeps
Ragulator working for mTORC1.

PMID 36476874 (2022, hTERT-RPE1 cells, only the abstract was read):
USP32 knockout leaves LAMTOR1 hyperubiquitinated. The ubiquitinated
form binds the V-ATPase poorly, Ragulator function falls, less mTOR
reaches lysosomes and mTORC1 activity drops. The authors describe the
signal as non-proteolytic, so this mark hides Ragulator from its
clients and does not send it to a protease.

The ubiquitin goes onto LAMTOR1 inside the intact Ragulator pool of
l11_arl5b. That pool ejects GTP from RagC (l08_ragulator_ragc), the
step that admits mTORC1 in l11_rragc, and also exchanges ARL5B. Vary
endosome_accessible_usp32 and follow free Ragulator, RagC-GDP and
surface mTORC1. The same USP32 pool serves RAB7A in l09_usp32. Count
Ragulator as free, checkpoint-bound or ubiquitinated, with one
ubiquitin on the last. This changes the default cell, since Ragulator
and USP32 both start at 1 U. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_rnf152 import charged, e2
from runs.contributions.l09_uba6 import ubiquitin
from runs.contributions.l09_usp32 import active as usp32
from runs.contributions.l11_arl5b import gef as ragulator
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LamtorUbiquitinCycle(Component):
    source = (
        "PMID 36476874 gives direction only. The ligase is unresolved. "
        "Assume a constant background ligase at 0.2/(U T) with the "
        "shared UBE2D donor, one ubiquitin per LAMTOR1, and full loss "
        "of Ragulator output while it is attached. Removal borrows the "
        "1/(U T) USP32 scale of l09_usp32, itself assumed. No measured "
        "marked fraction is implied. Turnover of the marked form is left "
        "out as slow against removal. Water buffered."
    )
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    eraser: Stock = reads_amount(U)
    ub: Stock = reads_amount(U)
    transfer = parameter(0.2 / (U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * donor * free,
                 per_cycle=[move(1, free, marked), move(1, donor, discharged)], publish_extent=True)
    clear = cycle(rate=removal * eraser * marked,
                  per_cycle=[move(1, marked, free), form(1, ub)], publish_extent=True)


marked = cell.stock(cytosol, "lamtor1_ub_ragulator", U)
# Free Ragulator keeps its policy and turnover in l11_arl5b.
parts: tuple[Component, ...] = (
    LamtorUbiquitinCycle(free=ragulator, marked=marked, donor=charged, discharged=e2,
                         eraser=usp32, ub=ubiquitin).named("l09_usp32_lamtor1_ub"),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
