"""P48167 RHEA:29823. Human alpha2-beta GlyR 4:1 stoichiometry,
PMID 34473954. Isolate the heteropentameric surface cohort. Compare
chloride return through KCC2 after identical glycine pulses with and
without beta. GlyT1 and GlyT2 consume the same bath agonist.

Count four alpha2 and one beta per delivered pentamer. Each chloride
transfer preserves combined bath and cytosolic chloride. Equal effective
volumes and zero voltage are illustrative. No inferred electrical current.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l03_grin1 import glycine
from runs.contributions.l06_slc6a14 import chloride_in, chloride_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GlyR2Beta(Component):
    source = (
        "Pool assembly and trafficking with 1 U/T delivery at 4 U alpha2 "
        "and 1 U beta. Stable chains over a short pulse. Approximate fast "
        "cooperative gating without appreciable ligand sequestration by "
        "Hill slope two and the 1 U GRIN1 ligand scale, independent of "
        "the number of binding sites. Borrow GABA channel permeability."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    assembly = parameter(0.25 / (U * T), nonnegative=True)
    permeability = parameter(1 / (U * T), nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    _open = ligand * ligand / (half * half + ligand * ligand)
    deliver = cycle(rate=assembly * alpha * beta,
                    per_cycle=[spend(4, alpha), spend(1, beta), form(1, surface)], publish_extent=True)
    enter = flow(source=outside, target=inside, rate=permeability * surface * _open * outside,
                 publish_total=True)
    leave = flow(source=inside, target=outside, rate=permeability * surface * _open * inside,
                 publish_total=True)


alpha = cell.stock(cytosol, "available_glra2", U)
beta = cell.stock(cytosol, "available_glrb", U)
surface = cell.stock(cytosol, "surface_glra2_glrb", U)
route = GlyR2Beta(alpha=alpha, beta=beta, surface=surface, ligand=glycine,
                  inside=chloride_in, outside=chloride_out)
# Gephyrin docking and surface loss (l02_glrb_gphn) both draw on the pentamer.
parts: tuple[Component, ...] = (route, Access(pool=surface).named("surface_glra2_glrb_access"))
start: dict[Stock, Quantity] = {alpha: 0 * U, beta: 0 * U, surface: 0 * U}
