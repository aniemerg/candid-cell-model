"""Conditional oocyte cytoplasm only. Compare 4E-T import and free
ribosomes at fixed maternal message. Released templates can initiate
again. Engaged chains finish after repression. Keep newly translated
cyclin distinct from the late mitotic APC substrate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l05_eif4enif1 import carrier
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class MaternalRetention(Component):
    source = (
        "C9JE40 PMID 20584987 and doi:10.1038/s41467-025-62971-9 "
        "Xenopus oocyte 4E-T and PATL2 association, cyclin B1 repression. "
        "Assume conserved participation of PATL2 in a human subset. "
        "One functional allotment each per stored transcript. Cap factors "
        "implicit. Borrow LSM14A 1 T capture at unit inputs and 2 T "
        "residence. No transcript decay during this short storage pulse."
    )
    protein: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    stored: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=capture * protein * partner * message,
                 per_cycle=[move(1, message, stored), spend(1, protein), spend(1, partner)])
    restore = cycle(rate=release * stored,
                    per_cycle=[move(1, stored, message), form(1, protein), form(1, partner)], publish_extent=True)


free, message, stored, engaged, product = (
    cell.stock(cytosol, name, U) for name in (
        "available_patl2", "maternal_ccnb1_mrna", "patl2_4et_ccnb1", "maternal_ccnb1_ribosomes", "new_maternal_ccnb1",
    )
)
parts: tuple[Component, ...] = (
    MaternalRetention(protein=free, partner=carrier, message=message, stored=stored),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=product).named("translate_maternal_ccnb1"),
    Access(pool=free).named("patl2_access"),
    synthesis(free, 0 * U / T, source="Conditional PATL2 cohort only."),
    degradation(free, 0.05 / T, source="Borrow free LSM14A lifetime."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, message, stored, engaged, product)}
