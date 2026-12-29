"""At equal extracellular GLP-1 input compare receptor occupancy
and Gs turnover as DPP4 is shed. Count free, bound and shortened
peptide once each. Each truncation also yields one dipeptide.
"""
from cellmodel import Component, Quantity, Stock, U, cycle, form, move, reads_amount
from runs.contributions.l05_soluble_dpp4 import soluble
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
surface = GlpTruncation(short=short, fragment=fragment, ligand=peptide, enzyme=enzyme)


class SolubleTruncation(Component):
    source = (
        "R-HSA-9023632 soluble DPP4(39-766). PMID 7883856 plasma "
        "products as above. Assume equal activity per available site "
        "in the shared extracellular volume. Use the existing soluble "
        "ectodomain before dispersal and the same free ligand budget. "
        "At matched initial total DPP4 vary shedding and compare both "
        "cleavage extents with remaining intact ligand."
    )
    enzyme: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    hydrolyze = cycle(rate=surface.activity * enzyme * ligand,
                      per_cycle=[move(1, ligand, product), form(1, fragment)], publish_extent=True)


parts: tuple[Component, ...] = (
    surface, SolubleTruncation(enzyme=soluble, ligand=peptide, product=short, fragment=fragment),
)
start: dict[Stock, Quantity] = {short: 0 * U, fragment: 0 * U}

