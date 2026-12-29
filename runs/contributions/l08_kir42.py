"""Q9NPI9. Pessia et al., J Physiol 532:359–367, Figs 4–5,
recombinant Kir4.2 and Kir4.2/Kir5.1 inhibition curves are close.
doi:10.1152/physrev.00016.2014 discusses renal proximal localization.
Supply Kir4.2 in the proximal case without assuming coexpression
with Kir4.1. The same KCNJ16 stock is available to either route.

Compare K available to Na/K ATPase at matched cytosolic protons.
Count four Kir4.2 per homomer and two Kir4.2 plus two Kir5.1 per
heteromer. Preserve the K total and the closed subunit cohort.
"""
from cellmodel import Component, Quantity, Stock, U, flow
from runs.contributions.l08_glut1 import downhill
from runs.contributions.l08_kir41 import RenalKir, five
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_mct1 import h_in
from runs.contributions.l10_nak import potassium_in, potassium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ProximalKir(RenalKir):
    source = (
        "Borrow Kir4.1 assembly and rectification, but assume the same "
        "1 U intracellular H midpoint for both Kir4.2 channel forms."
    )
    _effective = RenalKir.permeability * (RenalKir.homo + RenalKir.mixed) / (1 + RenalKir.protons / (1 * U))
    enter = flow(source=RenalKir.outside, target=RenalKir.inside,
                 rate=_effective * downhill.of(RenalKir.outside, RenalKir.inside), publish_total=True)
    leave = flow(source=RenalKir.inside, target=RenalKir.outside,
                 rate=0.5 * _effective * downhill.of(RenalKir.inside, RenalKir.outside), publish_total=True)


four = cell.stock(cytosol, "available_kcnj15", U)
homo = cell.stock(cytosol, "basolateral_kir42", U)
mixed = cell.stock(cytosol, "basolateral_kir42_kir51", U)
route = ProximalKir(four=four, five=five, homo=homo, mixed=mixed, protons=h_in,
                    inside=potassium_in, outside=potassium_out)
parts: tuple[Component, ...] = (route, Access(pool=five).named("kir51_access"))
start: dict[Stock, Quantity] = {four: 0 * U, homo: 0 * U, mixed: 0 * U}
