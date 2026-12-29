"""At fixed neuronal ROBO3.1 input vary available MSI1. Compare
shared ribosome demand with equal ROBO3.2 input. One ribosome per
initiated chain, released on completion without consuming a template.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MusashiResponse(Component):
    source = (
        "Reactome 99 R-HSA-9011347 black box, PMID 20696379 mouse "
        "precerebellar neurons. Assume conserved positive response in "
        "a human neuronal cohort. Read available MSI1 without assigning "
        "direct binding stoichiometry. Assume half basal loading with "
        "another half saturating at high MSI1, half response at 1 U. "
        "Match ordinary translation completion, buffering membrane "
        "targeting and holding template and regulator over this pulse."
    )
    regulator: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    baseline = parameter(0.5 / (U * T), nonnegative=True)
    gain = parameter(0.5 / (U * T), nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    initiate = flow(source=free, target=engaged,
                    rate=message * free * (baseline + gain * regulator / (1 * U + regulator)),
                    publish_total=True)
    complete = cycle(rate=turnover * engaged,
                     per_cycle=[move(1, engaged, free), form(1, product)], publish_extent=True)


msi1, message, engaged, product = (
    cell.stock(cytosol, name, U) for name in
    ("available_msi1", "robo3_1_mrna", "robo3_1_ribosomes", "robo3_1_new_chain")
)
route = MusashiResponse(regulator=msi1, message=message, free=tr.free, engaged=engaged, product=product)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {s: 0 * U for s in (msi1, message, engaged, product)}
