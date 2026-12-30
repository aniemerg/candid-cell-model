"""Steroid interconversion in the ER lumen, indexed as in l10_adpgk.

P28845 rows 228177-78 (IDA). PMID 15090536 showed reciprocal stimulation
of cortisone reduction and hexose-6-phosphate oxidation in rat liver
microsomes. Borrow coupling through luminal NADP(H). Use available ADPGK
product as substrate, without claiming it is the main physiological source.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_adpgk import g6p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LuminalRedox(Component):
    source = (
        "Keep ER cofactors separate from cytosolic pentose metabolism. "
        "Combine H6PD oxidation and lactone opening to 6-phosphogluconate. "
        "Bidirectional HSD11B1, buffered protons and water. Omit steroid "
        "exit over a short pulse. No concentration or endocrine prediction."
    )
    h6pd: Stock = reads_amount(U)
    hsd: Stock = reads_amount(U)
    sugar: Stock = reads_amount(U)
    gluconate: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    cortisone: Stock = reads_amount(U)
    cortisol: Stock = reads_amount(U)
    # Equal assumed unit-input estimates (1 T) isolate direction set by
    # cofactor supply, without imposing irreversible steroid reduction.
    generation = parameter(1 / (U * U * T), nonnegative=True)
    forward = parameter(1 / (U * U * T), nonnegative=True)
    reverse = parameter(1 / (U * U * T), nonnegative=True)
    oxidize_sugar = cycle(rate=generation * h6pd * sugar * oxidized,
                          per_cycle=[move(1, sugar, gluconate), move(1, oxidized, reduced)])
    reduce = cycle(rate=forward * hsd * cortisone * reduced,
                   per_cycle=[move(1, cortisone, cortisol), move(1, reduced, oxidized)],
                   publish_extent=True)
    oxidize = cycle(rate=reverse * hsd * cortisol * oxidized,
                    per_cycle=[move(1, cortisol, cortisone), move(1, oxidized, reduced)],
                    publish_extent=True)


h6pd, hsd, gluconate, nadp, nadph, cortisone, cortisol = (
    cell.stock(cytosol, "er_" + name, U) for name in (
        "h6pd", "hsd11b1", "6_phosphogluconate", "nadp", "nadph", "cortisone", "cortisol",
    )
)
route = LuminalRedox(h6pd=h6pd, hsd=hsd, sugar=g6p, gluconate=gluconate,
                     oxidized=nadp, reduced=nadph, cortisone=cortisone, cortisol=cortisol)
parts: tuple[Component, ...] = (route, *(
    process for protein in (h6pd, hsd) for process in (
        synthesis(protein, 0.1 * U / T, source="Assume balanced luminal maturation at unit stock."),
        degradation(protein, 0.1 / T, source="Assume ADPGK scenario lifetime of 10 T."),
    )
))
# Add 1 U cortisone. Initial NADP limits sugar oxidation to 0.25 U
# without cofactor reuse. Steroid and NADP(H) sums are separately conserved.
start: dict[Stock, Quantity] = {
    h6pd: 1 * U, hsd: 1 * U, gluconate: 0 * U, nadp: 0.25 * U,
    nadph: 0 * U, cortisone: 0 * U, cortisol: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_h6pd = measured_lifetime("H6PD", h6pd)
parts = life_h6pd.renew(parts)
start.update(life_h6pd.start)
