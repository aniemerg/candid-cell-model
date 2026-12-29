"""Q7Z7K0. Stabilization and release of an early COX1 intermediate.

PMC5331208 Fig 7G and PMID 28082314 human cells support CMC1
association with COX1:COA3:COX14 followed by release before COX4.
Represent one occupied IMS-facing opportunity. Select an optional
protected pass yielding a committed COX4-ready cohort. Unprotected
early complexes may dissociate and expose COX1 to existing turnover,
or incorporate COX4 directly via l02_cox14. No CMC1 in either final
complex. Use matrix indexing for the IMS-facing membrane.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cox14 import co1, free, held, inserted, paired
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class EarlyProtection(Component):
    source = (
        "Assume unit encounters as for MITRAC, a 1 T protected "
        "interval and 4 T mean unprotected lifetime. The committed "
        "form is an effective change in stability, not another subunit."
    )
    factor: Stock = reads_amount(U)
    early: Stock = reads_amount(U)
    site: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    ready: Stock = reads_amount(U)
    imported: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    off = parameter(0.25 / T, nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(1 / T, nonnegative=True)
    capture = parameter(1 / (U * T), nonnegative=True)
    split = cycle(rate=off * early, per_cycle=[move(1, early, site), form(1, client)])
    protect = cycle(rate=binding * early * factor,
                    per_cycle=[move(1, early, protected), spend(1, factor)])
    leave = cycle(rate=release * protected,
                  per_cycle=[move(1, protected, ready), form(1, factor)], publish_extent=True)
    recruit = cycle(rate=capture * ready * imported,
                    per_cycle=[move(1, ready, paired), spend(1, imported)], publish_extent=True)


factor = cell.stock(matrix, "ims_cmc1", U)
protected = cell.stock(matrix, "mitrac_cox14_coa3_co1_cmc1", U)
ready = cell.stock(matrix, "mitrac_co1_after_cmc1", U)
# PMID 29449567 non-dividing hepatocyte median of two (69.422,
# 68.295 h). Apply to free CMC1 on the 10 min/T citrin scale.
# Total 331000 copies (PMID 35579278) cannot specify free fraction.
loss = 0.693147 / (68.8585 * 6 * T)
parts: tuple[Component, ...] = (
    Access(pool=held).named("early_mitrac_access"),
    Access(pool=factor).named("cmc1_access"),
    EarlyProtection(factor=factor, early=held, site=free, client=co1, protected=protected,
                    ready=ready, imported=inserted, paired=paired),
    synthesis(factor, 0 * U / T, source="Optional mature CMC1 delivery."),
    degradation(factor, loss, source="Hepatocyte proxy for free CMC1."),
)
# Delay COX4 input and compare COX1 retention across factor pulses.
# Protected and ready both hold one COX1 and COX14:COA3 unit.
# Only protected retains CMC1.
start: dict[Stock, Quantity] = {s: 0 * U for s in (factor, protected, ready)}
