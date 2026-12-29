"""Q9BY41 RHEA:58196. PMID 29109148 reports recombinant HDAC8
reactivity on H3K9ac peptides and strong suppression of activity
in nucleosomes compared with histone octamers. Use a conditional
nuclear pulse with access to SAGA sites. Endogenous K9 targeting
in this cell is uncertain. BRD4 recruitment sees remaining K9ac.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l07_saga import k9_ac, k9_free
from runs.contributions.l07_sin3b import acetate
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class K9Hydrolysis(Component):
    source = (
        "Use 0.4/(U T) from l07_pwwp2a as an accessible-site reference "
        "and assume a 130-fold chromatin penalty inspired by the in vitro "
        "octamer comparison. No quantitative transfer of peptide rates. "
        "Assume water in excess and active metal-loaded nuclear enzyme."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter((0.4 / 130) / (U * T), nonnegative=True)
    hydrolyze = cycle(rate=activity * enzyme * substrate,
                      per_cycle=[move(1, substrate, free), form(1, released)])


active = cell.stock(nucleus, "chromatin_accessible_hdac8", U)
parts: tuple[Component, ...] = (
    K9Hydrolysis(enzyme=active, substrate=k9_ac, free=k9_free, released=acetate),
    synthesis(active, 0 * U / T, source="No replacement during the optional recruitment pulse."),
    degradation(active, 0.05 / T, source="Borrow 20 T effective nuclear NuRD lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
