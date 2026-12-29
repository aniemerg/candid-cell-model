"""Optional islet Golgi exchange separate from surface NIPA1 uptake.

Compare magnesium available to APC1 and SLC41A1 after a Golgi pulse.
Include lumen, cytosol, bath, matrix and bound forms in the Mg ledger.
No insulin secretion or net physiological direction inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l03_dystroglycan import golgi_stock
from runs.contributions.l07_slc41a1 import mg_in
from runs.protein_turnover import degradation, synthesis


class GolgiMagnesium(Component):
    source = (
        "Q6NVV3 RHEA:29827. PMID 32439805 human islet expression and "
        "mouse Min6-K8 Golgi localization. Treat magnesium transport "
        "across Golgi as a hypothesis. Assume passive exchange, zero "
        "voltage, equal effective volumes and buffered countercharge. "
        "Use dilute 0.05/T at unit carrier matching SLC41A1 reference "
        "flux without assigning sodium coupling."
    )
    carrier: Stock = reads_amount(U)
    cyt: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    passage = parameter(0.05 / (U * T), nonnegative=True)
    release = flow(source=lumen, target=cyt, rate=passage * carrier * lumen, publish_total=True)
    fill = flow(source=cyt, target=lumen, rate=passage * carrier * cyt, publish_total=True)


active = golgi_stock("active_nipal1")
lumen = golgi_stock("free_magnesium")
parts: tuple[Component, ...] = (
    GolgiMagnesium(carrier=active, cyt=mg_in, lumen=lumen),
    synthesis(active, 0 * U / T, source="Conditional islet Golgi pulse."),
    degradation(active, 0.05 / T, source="Borrow NIPA1 illustrative 20 T residence."),
)
start: dict[Stock, Quantity] = {active: 0 * U, lumen: 0 * U}
