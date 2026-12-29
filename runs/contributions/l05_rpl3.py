"""P39023. Human pre-60S PMID 32669547 and histidine methylation
PMID 33693809 support following one RPL3 through nucleolar assembly.
At a fixed pulse of RPL3 message draw one large coding set away from
RPL31-only assembly. Other proteins and intervening rRNA processing
remain implicit. Borrow RPL31 import and capture (1/T and 1/(U T)).
The closed template consumes ribosome capacity only during translation.
Follow Tyr transfer after METTL18 competition with export. Count
both methylation states and newly engaged particles as carrying uL3."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.protein_turnover import degradation
from runs.nuclear_inventory import cell
from cellmodel import flow, share, proportional
from runs.nuclear_inventory import nucleus
from runs.contributions import translation as tr
from runs.contributions.l05_mettl18 import bare
from runs.contributions.l05_processome import remainder


class MethylationSubstrate(Component):
    source = __doc__
    protein: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    rrna: Stock = reads_amount(U)
    bare: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(protein, capacity=ceiling * protein, grant=proportional)
    transit = parameter(1 / T, nonnegative=True)
    enter = flow(source=protein, target=imported, rate=transit * protein)
    capture = parameter(1 / (U * T), nonnegative=True)
    incorporate = cycle(rate=capture * imported * rrna,
                        per_cycle=[spend(1, imported), spend(1, rrna), form(1, bare)],
                        publish_extent=True)


protein = cell.stock(cytosol, "free_rpl3", U)
imported = cell.stock(nucleus, "free_rpl3", U)
message = cell.stock(cytosol, "rpl3_mrna", U)
engaged = cell.stock(cytosol, "rpl3_ribosomes", U)
reaction = MethylationSubstrate(
    protein=protein,
    imported=imported,
    message=message,
    engaged=engaged,
    rrna=remainder,
    bare=bare,
)
parts: tuple[Component, ...] = (reaction, 
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=protein).named("translate_rpl3"),
    degradation(protein, 0.1 / T, source="Borrow RPL31 loss for free cytosolic protein."),
)
start: dict[Stock, Quantity] = {
    protein: 0 * U,
    imported: 0 * U,
    message: 0 * U,
    engaged: 0 * U,
}
