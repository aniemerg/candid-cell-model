"""Q00059, PMID 24413562. Human mitochondrial initiation complex.
Use a distinct accessible light-strand promoter cohort and one
TFAM, POLRMT and TFB2M per occupied initiation site. Count only
productive long transcripts. Exclude short replication primers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_tfam import free
from runs.contributions.l03_tfb1m import minor
from runs.contributions.l03_slc25a36 import polrmt
from runs.contributions.l03_mterf1 import approaching
from runs.contributions.l03_light_glu import primary
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class LightInitiation(Component):
    source = (
        "Borrow TFAM packaging slopes. Lump polymerase and factor "
        "recruitment at unit demand per T for unit stocks. Assume "
        "one T to escape retaining promoter TFAM, then 2 T transit "
        "to MTERF1. Buffer elongation factors and nucleotide supply. "
        "Count only the Glu-ND6 segment passed during transit."
    )
    site: Stock = reads_amount(U)
    tfam: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    polymerase: Stock = reads_amount(U)
    opener: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    elongating: Stock = reads_amount(U)
    late: Stock = reads_amount(U)
    transcript: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.2 / T, nonnegative=True)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    escape = parameter(1 / T, nonnegative=True)
    transit = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=binding * site * tfam,
                 per_cycle=[move(1, site, occupied), spend(1, tfam)])
    leave = cycle(rate=release * occupied,
                  per_cycle=[move(1, occupied, site), form(1, tfam)])
    recruit = cycle(rate=assembly * occupied * polymerase * opener,
                    per_cycle=[move(1, occupied, complexed), spend(1, polymerase), spend(1, opener)])
    start_run = cycle(rate=escape * complexed,
                      per_cycle=[move(1, complexed, occupied), form(1, opener), form(1, elongating)])
    traverse = cycle(rate=transit * elongating,
                     per_cycle=[move(1, elongating, late), form(1, transcript)], publish_extent=True)


site, occupied, complexed, elongating = (
    cell.stock(matrix, name, U) for name in (
        "accessible_lsp", "tfam_lsp", "tfam_lsp_polrmt_tfb2m", "light_elongating_polrmt",
    )
)
parts: tuple[Component, ...] = (
    LightInitiation(site=site, tfam=free, occupied=occupied, polymerase=polrmt, opener=minor,
                    complexed=complexed, elongating=elongating, late=approaching, transcript=primary),
    Access(pool=occupied).named("tfam_lsp_access"),
    Access(pool=minor).named("tfb2m_initiation_access"),
    Access(pool=polrmt).named("polrmt_initiation_access"),
)
# Compare Glu processing and available polymerase as TFAM varies.
# Site total includes occupied and complexed, each protecting one TFAM.
start: dict[Stock, Quantity] = {s: 0 * U for s in (site, occupied, complexed, elongating)}
