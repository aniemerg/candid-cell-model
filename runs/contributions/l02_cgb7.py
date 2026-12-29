"""P0DN87 type 1 beta subunit. Choose a placental producer pulse
with CGA and CGB7 in place of gonadotrope LH and FSH beta inputs.
Use separate recipient conditions with extracellular hCG and LHCGR
in place of precursor inputs. No transfer time or autocrine role
inferred. Retain FSHR specificity for its own ligand.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l09_cga import route
from runs.contributions.l02_fshr import FshDispatch, SurfaceEngagement, gs, partner, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ChorionicDispatch(FshDispatch):
    source = "Assume mature glycans and constitutive 2 T secretion per intact CGA:CGB7."


class LhcgrCoupling(SurfaceEngagement):
    source = (
        "doi:10.1038/s41586-021-03924-2 active LHCGR with CG and Gs. "
        "Apply to the CGB7 form without an affinity difference. One "
        "hormone per receptor, borrow FSHR unit kinetics only."
    )


assembly, states = route("cgb7")
outside, receptor, occupied = (
    cell.stock(cytosol, name, U) for name in (
        "extracellular_hcg_type1", "surface_lhcgr", "surface_lhcgr_hcg_type1",
    )
)
parts: tuple[Component, ...] = (
    *assembly,
    ChorionicDispatch(golgi=states[-1], outside=outside),
    LhcgrCoupling(receptor=receptor, ligand=outside, occupied=occupied, trimer=gs.trimer,
                  active=gs.active, partners=partner, donor=gtp, released=gdp),
)
# Compare COPII use across CGB7 pulses or cyclase output across LHCGR
# pulses. Count occupied and outside once in both subunit totals.
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, outside, receptor, occupied)}
