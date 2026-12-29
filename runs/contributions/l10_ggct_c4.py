"""MAR06971 reverse cleavage. At equal CTH supply compare oxoproline
delivery to OPLAH across ALT1 loading. GCL consumes ATP to form the
dipeptide. GGCT returns the C4 amino acid, OPLAH can recover the C5
acid for another ATP. No unpowered GGCT condensation inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l03_ggct import active, cyclic, ga, intermediate
from runs.contributions.l06_cth import Ligation, gcl, glutamate, atp_c, adp_c, phosphate_c
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_gpt_c4 import amino
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlutamylC4Formation(Ligation):
    source = (
        "PMID 9637733 recombinant human GCL alpha-aminobutyrate "
        "assay. Assume dilute alternative substrate at the cysteine "
        "scale 2/(U³ T), using only free GCL after GSH feedback."
    )


class GlutamylC4Cleavage(Component):
    source = (
        "EC 4.3.2.9 includes L-2-aminobutanoate derivatives. Borrow "
        "PMID 18515354 human alanine dipeptide Km 2 mM at 1 mM/U "
        "and l03_ggct 1/T turnover. Trace C4 peptide senses competing "
        "Ala and Cys peptides without appreciably displacing them."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    amino: Stock = reads_amount(U)
    cyclic: Stock = reads_amount(U)
    ala: Stock = reads_amount(U)
    cys: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    release = cycle(rate=turnover * enzyme * substrate / (2 * U + ala + cys + substrate),
                    per_cycle=[move(1, substrate, amino), form(1, cyclic)], publish_extent=True)


peptide = cell.stock(cytosol, "gamma_glutamyl_l_2_aminobutyrate", U)
parts: tuple[Component, ...] = (
    GlutamylC4Formation(enzyme=gcl, substrate=glutamate, partner=amino, product=peptide,
                        atp=atp_c, adp=adp_c, phosphate=phosphate_c),
    GlutamylC4Cleavage(enzyme=active, substrate=peptide, amino=amino, cyclic=cyclic,
                       ala=ga, cys=intermediate),
    Access(pool=amino).named("aminobutyrate_access"),
)
start: dict[Stock, Quantity] = {peptide: 0 * U}
