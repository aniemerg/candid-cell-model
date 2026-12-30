"""Optional IMPA2 access to the L-1-phosphate made by ISYNA1.

At equal cyclization input compare CDIPT delivery with and without
IMPA2 alongside IMPA1. Retain one inositol ring and release one
phosphate. Do not relabel BPNT1-derived 4-phosphate as 1-phosphate.
"""
from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l05_impa1 import inositol
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_isyna1 import mono
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ConditionalImpaTwo(Component):
    source = (
        "O14732 RHEA:24056. PMID 17068342 recombinant IMPA2 shows "
        "inositol monophosphatase activity with higher pH and magnesium "
        "requirements than IMPA1. Borrow 5 mM myo-inositol 1-P Km "
        "as a proxy for L-1-P at l10_isyna1 scale 0.1 mM/U. Specific "
        "intracellular substrate uncertain. Assume permissive Mg-loaded "
        "sites, buffered water and 1/T maximal turnover like ISYNA1."
    )
    enzyme: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    release = cycle(rate=turnover * enzyme * mono / (50 * U + mono),
                    per_cycle=[move(1, mono, free), form(1, pi)], publish_extent=True)


active = cell.stock(cytosol, "active_impa2_sites", U)
reaction = ConditionalImpaTwo(enzyme=active, mono=mono, free=inositol, pi=phosphate_c)
# IMPA2 forms a 2-chain enzyme. Mature IMPA2 counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
impa2_assembly = homomer(
    "IMPA2", cytosol, active, ((1, 1, 2),),
    particles=False, association=0.5 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB O14732 (IMPA2), RHEA:24056. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
parts: tuple[Component, ...] = (
    reaction, Access(pool=mono).named("isyna1_product_access"),
    synthesis(impa2_assembly.chain, 0 * U / T, source="Optional permissive active pulse only."),
    degradation(active, 0.1 / T, source="Borrow IMPA1 mean active lifetime of 10 T."),
)
start: dict[Stock, Quantity] = {active: 0 * U}


# IMPA2 delivery ends at free chains. Assembly controls catalytic competence.
expression_birth = expression_sources.replace_supply(
    parts, "IMPA2", impa2_assembly.chain, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
parts = (*parts, *impa2_assembly.parts)
start.update(impa2_assembly.start)
