"""Q9H0H3. PMID 27664236 supports CUL3-KLHL25 targeting ACLY
in human cells. PMID 31873304 resolves tetrameric ACLY. Interpret
the shared active amount as subunit equivalents in rapidly exchanging
tetramers. Assume rapid reassembly of the remaining subunits after
withdrawal. Compare citrate splitting and free 4E-BP1 turnover at fixed
KLHL25 supply. Count held in both active ligase and ACLY totals,
tagged, busy and products in ACLY alongside basal replacement.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l05_klhl25 import active, donor
from runs.contributions.l09_btrc import PerRecognition
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l10_acly import acly
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AclySelection(PerRecognition):
    source = (
        "One eligible chain per functional ligase set. Borrow PER1 "
        "recognition 1/(U T), release 0.5/T and one charged package "
        "transfer 1/(U T). Return intact ligase after commitment."
    )


held, tagged, busy, products = states = tuple(cell.stock(cytosol, name, U) for name in (
    "klhl25_acly", "tagged_acly", "proteasome_acly", "acly_peptide_units",
))
parts: tuple[Component, ...] = (
    AclySelection(ligase=active, client=acly, bound=held, package=donor, tagged=tagged),
    Access(pool=active).named("active_klhl25_access"),
    Access(pool=acly).named("cytosolic_acly_access"),
    Access(pool=held).named("klhl25_acly_access"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("deliver_acly"),
    Process(bound=busy, free=free, products=products).named("process_acly"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
