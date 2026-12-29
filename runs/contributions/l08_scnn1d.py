"""P51172 RHEA:34963. Optional human apical delta1-beta-gamma ENaC.
doi:10.1152/ajplung.00331.2011 reports external sodium half-saturation
53.1 mM for delta1 and 62.8 mM for delta2. Use delta1 only, 53.1/45 U
with the alpha ENaC mapping. Assume 1:1:1 assembly by analogy with
the alpha structure and mutually exclusive alpha or delta incorporation.

At fixed beta and gamma compare alpha delivery and Na/K pump recovery
with or without delta1. Each surface channel and retired channel counts
one beta and one gamma. Na entry and exit conserve bath plus cytosol.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l05_enac import beta, gamma, sodium_in, sodium_out
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class DeltaEnac(Component):
    source = (
        "Borrow alpha assembly and dilute permeability, equal volumes "
        "and zero voltage. Approximate symmetric saturation using the "
        "external midpoint. Omit pH dependence and separate self-inhibition. "
        "Allow the two unit partner requests per T before rationing."
    )
    d: Stock = reads_amount(U)
    b: Stock = reads_amount(U)
    g: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    assembly = parameter(1 / (U * U * T), nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    km = parameter((53.1 / 45) * U, within=(0.001, 1000))
    _rate = permeability * surface * km / (km + ni + no)
    deliver = cycle(rate=assembly * d * b * g,
                    per_cycle=[spend(1, d), spend(1, b), spend(1, g), form(1, surface)],
                    publish_extent=True)
    entry = flow(source=no, target=ni, rate=_rate * no, publish_total=True)
    exit_na = flow(source=ni, target=no, rate=_rate * ni, publish_total=True)


delta = cell.stock(cytosol, "scnn1d_delta1_ready", U)
active = cell.stock(cytosol, "surface_enac_d1bg", U)
route = DeltaEnac(d=delta, b=beta, g=gamma, surface=active, ni=sodium_in, no=sodium_out)
parts: tuple[Component, ...] = (
    route,
    Access(pool=beta).named("enac_beta_access"),
    Access(pool=gamma).named("enac_gamma_access"),
    synthesis(delta, 0 * U / T, source="Optional stable precursor pulse."),
    degradation(active, 0.1 / T, source="Borrow alpha ENaC 10 T surface lifetime."),
)
start: dict[Stock, Quantity] = {delta: 0 * U, active: 0 * U}
