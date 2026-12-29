"""MAR01457, P14324 cytosol. Compare TRIT1 modification and GGPS1
elongation with and without FDPS. IDI1 supplies DMAPP. Two sequential
IPP additions yield a C15 chain and two PPi via C10 geranyl diphosphate.
FPP also feeds back on MVK independently of direct FDPS inhibition.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_dolichol import fpp, ipp, ppi
from runs.contributions.l06_trit1 import donor as dmapp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class FarnesylAssembly(Component):
    source = (
        "Human FPPS PMID 28098152 allosteric FPP Kd 5-6 micromolar. "
        "Use midpoint at MVK 100 micromolar/U under rapid binding with "
        "negligible sequestration and complete inhibition of occupied sites. "
        "Assume accessible GPP, equal 1 U substrate scales, Mg repletion "
        "and shared 1/T turnover like IDI1. Exclude GGPS1 initiation."
    )
    enzyme: Stock = reads_amount(U)
    starter: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activity = parameter(1 / T, nonnegative=True)
    kd = parameter(0.055 * U, within=(0.001, 1000))
    _rate = (activity * enzyme * kd / (kd + product) * donor / (1 * U + donor)
             / (1 * U + starter + intermediate))
    initiate = cycle(rate=_rate * starter,
                     per_cycle=[move(1, starter, intermediate), spend(1, donor), form(1, released)],
                     publish_extent=True)
    extend = cycle(rate=_rate * intermediate,
                   per_cycle=[move(1, intermediate, product), spend(1, donor), form(1, released)],
                   publish_extent=True)


active = cell.stock(cytosol, "active_fdps", U)
gpp = cell.stock(cytosol, "geranyl_diphosphate", U)
route = FarnesylAssembly(enzyme=active, starter=dmapp, donor=ipp, intermediate=gpp,
                          product=fpp, released=ppi)
parts: tuple[Component, ...] = (
    route,
    synthesis(active, 0.05 * U / T, source="Assume balanced supply at unit active abundance."),
    degradation(active, 0.05 / T, source="Borrow IDI1 mean lifetime 20 T."),
)
start: dict[Stock, Quantity] = {active: 1 * U, gpp: 0 * U}
