"""A8TX70 COL6A5. An alternative third chain for collagen VI.

PMID 18400749 described the alpha4, alpha5 and alpha6 chains as
alpha3-like. Transfected mouse alpha4 joined endogenous alpha1 and
alpha2 into secreted trimers, and the authors concluded the new
chains probably substitute for alpha3. For human alpha5 that is an
inference, not a demonstrated assembly. PMID 28344315 places COL6A5
in extracellular matrix by proteomics (HDA) and gives no amounts.

Physical step: one ER alpha5 folds with one alpha1 and one alpha2
of l02_col6 into a collagen VI monomer. That monomer enters the
shared dimer, tetramer, COPII export and secreted pools. Alpha5
therefore competes with alpha3 for the two common chains and can
sustain tetramer export, and its matrix partners, when alpha3 is
limiting. Arrival is conditional at zero for its restricted tissue
distribution. Mixed and alpha5-only assemblies are not told apart.

The pooled monomer now carries either third chain. Alpha3 plus
alpha5 chains equal free chains + monomer + 2 dimer + 4 times all
tetramer states. This fold extent separates the alpha5 share.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l02_col6 import monomer, one, two
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaFiveFold(Component):
    source = (
        "Borrow the canonical 1/(U U T) chain association of "
        "l02_col6, triple helix formation included, so alpha3 and "
        "alpha5 split alpha1 and alpha2 by abundance alone. Their "
        "relative efficiency is unknown. Disulfides and hydroxylation "
        "donors buffered as there."
    )
    one: Stock = reads_amount(U)
    two: Stock = reads_amount(U)
    five: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    associate = parameter(1 / (U * U * T), nonnegative=True)
    fold = cycle(rate=associate * one * two * five,
                 per_cycle=[spend(1, one), spend(1, two), spend(1, five), form(1, monomer)],
                 publish_extent=True)


five = cell.stock(cytosol, "collagen_vi_er_alpha5", U)
parts: tuple[Component, ...] = (
    AlphaFiveFold(one=one, two=two, five=five, monomer=monomer).named("l02_col6a5_fold"),
    Access(pool=five).named("l02_col6a5_chain_access"),
    synthesis(five, 0 * U / T, source="Conditional ER arrival of processed alpha5 chain."),
    degradation(five, 0.1 / T, source="Assume a 10 T ER lifetime for an unassembled chain."),
)
start: dict[Stock, Quantity] = {five: 0 * U}
