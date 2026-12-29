"""R-HSA-9012597, PMID 9537447. Select the matrix GOT2 route
in the forward limit with MPST drawing down mercaptopyruvate.
One cysteine supplies the three-carbon sulfur donor and transfers
its nitrogen to one 2OG. Compete with NFS1 and mitochondrial CARS2
for cysteine. Reuse the PLP-loaded GOT2 dimer and its turnover.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_niaufx import cys
from runs.contributions.l03_got2 import active, alpha_ketoglutarate, glutamate
from runs.contributions.l03_mpst import donor


class CysteineTransamination(Component):
    source = (
        "PMC6346071 describes aspartate, sulfinate and cysteine as "
        "alternative donors. Borrow the dilute minor-substrate scale "
        "0.143/50 per U² per T from l03_got2_sulfinate as a proxy, "
        "not measured cysteine specificity. Pool both active sites "
        "and rapid PLP regeneration. Assume low enzyme occupancy."
    )
    enzyme: Stock = reads_amount(U)
    cysteine: Stock = reads_amount(U)
    keto: Stock = reads_amount(U)
    mercaptopyruvate: Stock = reads_amount(U)
    glu: Stock = reads_amount(U)
    activity = parameter((0.143 / 50) / (U * U * T), nonnegative=True)
    transfer = cycle(rate=activity * enzyme * cysteine * keto,
                     per_cycle=[move(1, cysteine, mercaptopyruvate), move(1, keto, glu)],
                     publish_extent=True)


parts: tuple[Component, ...] = (
    CysteineTransamination(enzyme=active, cysteine=cys, keto=alpha_ketoglutarate,
                           mercaptopyruvate=donor, glu=glutamate),
)
start: dict[Stock, Quantity] = {}
