"""PMID 26499266 reports basal cAMP roughly 25 and 6 times empty
vector for two natural GPR114 splice forms in cultured cells. PMID
35418678 supports active Gs coupling. Compare equal mature surface
pulses of the higher and lower forms and follow free heterotrimer,
adrenergic access and cAMP. Each occupied receptor holds one alpha
and one beta-gamma with GDP already released. Shared GTP loading
returns the receptor. No extracellular ligand assigned.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l12_gpr52 import SelfActivation, trimer, partner, gtp, gdp, active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BasalAdhesion(SelfActivation):
    source = (
        "Borrow GPR52 coupling and nucleotide loading 2/(U T). Assume "
        "matched surface abundance and linear transduction to scale "
        "only encounter by baseline-subtracted cAMP ratio 5/24. "
        "This is an illustrative efficacy proxy, not a measured rate."
    )


parts: tuple[Component, ...] = ()
start: dict[Stock, Quantity] = {}
for label, efficacy in (("higher", 1), ("lower", 5 / 24)):
    name = "adgrg5_" + label
    receptor = cell.stock(cytosol, name + "_surface", U)
    joined = cell.stock(cytosol, name + "_nucleotide_free_gs", U)
    parts += (
        BasalAdhesion(receptor=receptor, gs=trimer, bound=joined, alpha=active,
                      pair=partner, donor=gtp, released=gdp,
                      bind=2 * efficacy / (U * T)).named(name + "_coupling"),
        synthesis(receptor, 0 * U / T, source="Optional mature surface input for this splice form."),
        degradation(receptor, 0.05 / T, source="Borrow 20 T free surface lifetime from GPR52."),
    )
    start.update({receptor: 0 * U, joined: 0 * U})
