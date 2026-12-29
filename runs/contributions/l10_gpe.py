"""At fixed GPCPD1 compare CHKB access and glycerol-3-P supply
with a pulse of deacylated PE versus none. Begin after deacylation.
Each C5 substrate yields a C2 amino alcohol and C3 phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_gpcpd1 import active, glycerol3p
from runs.contributions.l06_chkb import ethanolamine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlycerophosphoethanolamineCleavage(Component):
    source = (
        "Human-GEM MAR00646, Q9NPB8. Purified mouse GDE5 in "
        "PMC2934633 gave GPE and GPC specific activities 0.34 and "
        "2.0 micromol/mg/min. Borrow their ratio for human dilute "
        "coefficients at equal substrate scaling, assuming similar "
        "affinities. Match l01_gpcpd1 Mg and buffered water."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    alcohol: Stock = reads_amount(U)
    phosphate_ester: Stock = reads_amount(U)
    activity = parameter(0.17 / (U * T), nonnegative=True)
    release = cycle(
        rate=activity * enzyme * substrate,
        per_cycle=[move(1, substrate, phosphate_ester), form(1, alcohol)], publish_extent=True,
    )


gpe = cell.stock(cytosol, "sn_glycero_3_phosphoethanolamine", U)
route = GlycerophosphoethanolamineCleavage(
    enzyme=active, substrate=gpe, alcohol=ethanolamine, phosphate_ester=glycerol3p,
)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {gpe: 0 * U}
