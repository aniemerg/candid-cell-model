"""R-HSA-9708812. PMID 19933153 locates tRF-1001 production from
a serine precursor in the cytoplasm of cultured human cells. Separate
this optional precursor and enzyme cohort from nuclear l05_elac2.
No estimate of the cytosolic fraction from the hepatocyte whole-cell
39,400 copies (PMID 35579278) or total half-life (PMID 29449567).

Assume leader removed and other maturation complete. The cut produces
one trailer and one end eligible for TRNT1. Follow that end to the
existing SARS1 pool. This reuse of the cleaved body is a hypothesis.
No signaling role assigned to trailer abundance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l05_angel2 as repair, l05_elac2 as nuclear
from runs.contributions.l10_psph import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class SerTrailer(Component):
    source = (
        "Borrow nuclear ELAC2 1/(U T) and cytosolic Tyr-end extension "
        "0.5/(U^3 T). Buffer water. Pool three additions with the "
        "second C rapid, charging two CTP and one ATP per mature end."
    )
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    trailer: Stock = reads_amount(U)
    trimmed: Stock = reads_amount(U)
    writer: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    cut = cycle(rate=nuclear.reaction.hydrolysis * enzyme * precursor,
                per_cycle=[move(1, precursor, trimmed), form(1, trailer)], publish_extent=True)
    complete = cycle(rate=repair.reaction.extension * writer * trimmed * ctp * atp,
                     per_cycle=[move(1, trimmed, mature), spend(2, ctp), spend(1, atp), form(3, ppi)],
                     publish_extent=True)


active, precursor, trailer, trimmed = (cell.stock(cytosol, key, U) for key in (
    "active_elac2", "ser_pretrna_with_trailer", "trf_1001", "ser_trna_before_cca",
))
parts: tuple[Component, ...] = (
    SerTrailer(enzyme=active, precursor=precursor, trailer=trailer, trimmed=trimmed,
               writer=repair.trnt1, ctp=repair.ctp, atp=repair.atp_c, ppi=repair.ppi, mature=free),
    synthesis(active, 0 * U / T, source="Optional active cytosolic fraction only."),
    degradation(active, 0.1 / T, source="Borrow TRNT1 loss scale for cytosolic ELAC2."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, precursor, trailer, trimmed)}
