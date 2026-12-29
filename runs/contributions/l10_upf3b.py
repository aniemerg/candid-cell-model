"""Partition an optional translation-competent host cohort before SMG1C.

R03 Q9BZI7 GO:0035145 IDA 667057–9, and GO:0000184 NAS 667023.
PMID 35451102, human HCT116 cells, supports an EJC-independent route
alongside UPF3-dependent surveillance. Represent accelerated selection
by UPF3B-EJC as a hypothesis. Supply only an eligible post-termination
message cohort, leaving ordinary ACTB and ALDH2 messages unchanged.

Follow new starts and SMG1C commitments. Count remaining templates plus
bound messages, qualifying RNA and all its downstream states. Product
does not consume a template. Each bound message also carries one shared
EJC and one UPF3B. Return both after handoff. UPF3B turnover is neglected
during this short pulse, and EJC assembly and return are lumped.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions import l04_ejc as ejc, l04_smg1 as nmd, translation
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class JunctionSelection(Component):
    source = (
        "Assume reversible opportunity for new starts until selection. "
        "Represent junction retention and UPF3B recruitment together. "
        "At unit inputs choose a 1 T encounter time, 1 T handoff and "
        "slower 5 T independent selection. No individual site geometry."
    )
    message: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    reader: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    basal = parameter(0.2 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(message, capacity=ceiling * message, grant=proportional)
    recognize = cycle(
        rate=binding * message * factor * reader,
        per_cycle=[spend(1, message), spend(1, factor), spend(1, reader), form(1, bound)],
    )
    handoff = cycle(
        rate=transfer * bound,
        per_cycle=[spend(1, bound), form(1, selected), form(1, factor), form(1, reader)],
        publish_extent=True,
    )
    independent = flow(source=message, target=selected, rate=basal * message, publish_total=True)


upf3b, message, bound, engaged, product = (
    cell.stock(cytosol, name, U) for name in (
        "free_upf3b", "surveillance_candidate_rna", "upf3b_ejc_rna",
        "candidate_engaged_ribosomes", "candidate_translation_product",
    )
)
selection = JunctionSelection(
    message=message, factor=upf3b, reader=ejc.free, bound=bound, selected=nmd.qualifying,
)
continued = translation.Translation(
    message=message, free=translation.free, engaged=engaged, product=product,
).named("translate_surveillance_candidate")
parts: tuple[Component, ...] = (selection, continued)
# Only the pre-existing UPF3B capacity is present until an RNA pulse is supplied.
start: dict[Stock, Quantity] = {
    upf3b: 0.5 * U, message: 0 * U, bound: 0 * U, engaged: 0 * U, product: 0 * U,
}
