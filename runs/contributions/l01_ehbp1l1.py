"""PMID 27552051 and PMC4739609. Model a polarized epithelial
pulse, extrapolating mouse intestinal DPP4 localization to human
surface delivery. Resolve only the first bMERB occupancy. Assume
endosomal EHBP1L1 recruits BIN1 after Rab8A-GTP capture, protecting
the Rab from GAP until release. Hepatocyte totals in PMID 35579278
cannot set the accessible intestinal fraction.

At matched waiting DPP4 vary available scaffold and compare
surface PYY cleavage and BIN1-dependent BACE1 sorting. Count one
DPP4 site across waiting, surface and shed forms before losses,
one scaffold and one Rab in each assembled state and one BIN1 in
the ternary. Use a finite preformed cohort without replenishment.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l02_pyy import enzyme
from runs.contributions.l06_bin1 import free
from runs.contributions.l08_rabin8 import active
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ApicalCapture(SkaPairing):
    source = "Assume sequential 1:1 encounters at 1/(U T), 2 T residence."


class ApicalDelivery(Component):
    source = (
        "Assume dynamin and fusion permissive and 1 T effective "
        "transit at 1 U ternary. Retain machinery for repeated use."
    )
    machinery: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    transport = parameter(1 / (U * T), nonnegative=True)
    delivery = flow(source=precursor, target=surface,
                    rate=transport * machinery * precursor, publish_total=True)


adapter, pair, ternary, cargo = states = tuple(cell.stock(cytosol, name, U) for name in (
    "endosomal_ehbp1l1", "ehbp1l1_rab8a_gtp", "ehbp1l1_rab8a_bin1", "preapical_dpp4",
))
parts: tuple[Component, ...] = (
    ApicalCapture(first=active, second=adapter, pair=pair).named("ehbp1l1_rab8a"),
    ApicalCapture(first=pair, second=free, pair=ternary).named("ehbp1l1_bin1"),
    Access(pool=pair).named("ehbp1l1_rab8a_access"),
    ApicalDelivery(machinery=ternary, precursor=cargo, surface=enzyme),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
