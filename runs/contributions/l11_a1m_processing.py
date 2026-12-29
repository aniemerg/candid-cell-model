"""Compare rearranged chromophore and LRP1 delivery after a
shared ferric hemoglobin pulse with variable haptoglobin. Count
intact free and buffered A1M with all three truncated states.
The fragment reports one truncation per chain. Processing itself
transfers no heme and leaves the exposure pool unchanged.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share
from runs.contributions.l11_a1m import a1m
from runs.contributions.l11_methemoglobin import fast
from runs.contributions.l11_ta1m import truncated
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class CarrierProcessing(Component):
    source = (
        "R-HSA-2203516 PMID 11877257 hemoglobin-associated terminal "
        "cleavage of human A1M. Select the free carrier. Use intact "
        "external ferric dimers as an exposure proxy without assigning "
        "protease identity or heme donation. Assume this response "
        "saturates at 1 U half exposure and approaches the 0.5/T "
        "A1M release scale. Borrow 2/T allocation from heme capture. "
        "Assume buffered water and no fragment reuse during the pulse."
    )
    intact: Stock = reads_amount(U)
    exposure: Stock = reads_amount(U)
    processed: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(intact, capacity=limit * intact, grant=proportional)
    cleavage = parameter(0.5 / T, nonnegative=True)
    truncate = cycle(rate=cleavage * intact * exposure / (1 * U + exposure),
                     per_cycle=[move(1, intact, processed), form(1, fragment)], publish_extent=True)


fragment = cell.stock(cytosol, "external_a1m_terminal_fragment", U)
parts: tuple[Component, ...] = (
    CarrierProcessing(intact=a1m, exposure=fast, processed=truncated, fragment=fragment).named("a1m_processing_carrierprocessing"),
)
start: dict[Stock, Quantity] = {fragment: 0 * U}
