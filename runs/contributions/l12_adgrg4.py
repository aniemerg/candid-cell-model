"""Q8IZF6. PMID 35418677, PDB 7WUJ supports an activated ADGRG4
beta subunit with one Gs. Follow only the exposed, signaling-competent
membrane fraction. PMID 37863265 reports an isolated extracellular
domain dimer. It does not determine competent beta abundance, so leave
that as a conditional epithelial input. No shear or cleavage law.

Vary the active beta pulse at fixed mobile trimer. Compare free
heterotrimer, exchange by other receptors and adenylyl cyclase use.
Count one beta, one alpha-s and one G beta-gamma per occupied state.
The complex contains no guanine after GDP release.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l12_gpr52 import SelfActivation, trimer, active, partner, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaCoupling(SelfActivation):
    source = (
        "Borrow 2/(U T) coupling and loading from GPR52 for equal "
        "exchange timing at unit inputs. Assume persistent activity "
        "after GTP binding releases both Gs partners."
    )


beta = cell.stock(cytosol, "active_surface_adgrg4_beta", U)
occupied = cell.stock(cytosol, "adgrg4_beta_empty_gs", U)
parts: tuple[Component, ...] = (
    BetaCoupling(receptor=beta, gs=trimer, bound=occupied, alpha=active,
                 pair=partner, donor=gtp, released=gdp),
    synthesis(beta, 0 * U / T, source="Effective appearance of signaling beta in intestinal cells."),
    degradation(beta, 0.05 / T, source="Assume 20 T accessible surface lifetime as for GPR52."),
)
start: dict[Stock, Quantity] = {beta: 0 * U, occupied: 0 * U}
