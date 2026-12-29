"""R-HSA-3791319, PMID 10809722. PMID 15241558 reports release
of the laminin-binding G3 region by recombinant MMP19 with loss
of crosslinking. Assume soluble G3 can still occupy the gamma1
site. Compare intact laminin-111 retention and beta1 engagement
with fragment rebinding enabled or disabled at matched cleavage.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_acan_mmp13 import AggrecanCollagenase
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_laminin111 import nidogen, laminin
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class NidogenSeparation(AggrecanCollagenase):
    source = (
        "Assume one MMP19 held on free linker at the surface MMP "
        "comparison rates of 1/(U T) and 0.2/T. Count released G3 "
        "and complementary material separately."
    )


class SolubleG3Contact(Component):
    source = (
        "Borrow intact capture at 1/(U T), assume 2 T residence "
        "like the adhesion contact without matrix stabilization."
    )
    fragment: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    complexed: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    bind = cycle(rate=capture * fragment * ligand,
                 per_cycle=[spend(1, fragment), spend(1, ligand), form(1, complexed)])
    detach = cycle(rate=release * complexed,
                   per_cycle=[form(1, fragment), form(1, ligand), spend(1, complexed)])


active, held, remainder, g3, contact = states = tuple(
    cell.stock(cytosol, "external_mmp19_" + label, U) for label in
    ("active", "nid1_bound", "nid1_remainder", "nid1_g3", "nid1_g3_laminin111")
)
parts: tuple[Component, ...] = (
    NidogenSeparation(enzyme=active, substrate=nidogen, bound=held, residual=remainder, released=g3),
    SolubleG3Contact(fragment=g3, ligand=laminin, complexed=contact),
    Access(pool=laminin).named("soluble_laminin111_access"),
    Access(pool=active).named("extracellular_mmp19_access"),
    synthesis(active, 0 * U / T, source="Optional extracellular processed enzyme pulse."),
    degradation(active, 0.05 / T, source="Borrow MMP13 mean free lifetime of 20 T."),
)
# Remainder equals G3 + contact after starting with intact linker alone.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
