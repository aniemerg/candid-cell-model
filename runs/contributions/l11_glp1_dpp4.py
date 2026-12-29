"""At equal extracellular GLP-1 input compare receptor occupancy
and Gs turnover as DPP4 is shed. Count free, bound and shortened
peptide once each. Each truncation also yields one dipeptide.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l05_gip import GipTruncation, enzyme
from runs.contributions.l05_glp1r import peptide
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlpTruncation(GipTruncation):
    source = (
        "R-HSA-9023633 full-length surface DPP4. PMID 7883856 "
        "human plasma GLP-1(7-36)amide to GLP-1(9-36)amide, "
        "20.4 ± 1.4 min half-life at 37 C in vitro. Use product "
        "identity only. Borrow GIP low-substrate coefficient 1/(U T) "
        "and 2/T free ligand access. Protect receptor-bound ligand "
        "and neglect truncated signaling in this Gs branch. Water "
        "buffered. Reuse existing DPP4 renewal and shedding."
    )


short = cell.stock(cytosol, "outside_glp1_9_36_amide", U)
fragment = cell.stock(cytosol, "outside_glp1_dipeptide", U)
parts: tuple[Component, ...] = (
    GlpTruncation(short=short, fragment=fragment, ligand=peptide, enzyme=enzyme),
)
start: dict[Stock, Quantity] = {short: 0 * U, fragment: 0 * U}
