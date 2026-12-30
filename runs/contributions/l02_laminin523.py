"""CPX-1784, inferred one O15230, P55268 and Q9Y6N6 per trimer.

Borrow beta-gamma pairing before alpha capture (laminin-111 work
PMID 9294185) and l01_laminin311 synthetic rates of 1/(U T).
Unfinished pairs retain beta2, competing with laminin-221 even before
export. Count only intact trimers against l11_copii capacity. Stop
at secretion. PMC3544786 describes a gamma3 difference relevant to
integrin recognition, so do not assume gamma1-like receptor binding.
"""
from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l11_copii as coat
from runs.contributions.l01_laminin311 import LamininAssembly
from runs.contributions.l12_laminin221 import beta
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaTwoAccess(Component):
    source = "Match the 2/T mobilization ceiling for gamma1 in l12_laminin221."
    available: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(available, capacity=limit * available, grant=proportional)


alpha = cell.stock(cytosol, "er_lama5", U)
gamma = cell.stock(cytosol, "er_lamc3", U)
dimer = cell.stock(cytosol, "er_lamb2_lamc3", U)
trimer, loaded, outbound, golgi, secreted = (
    cell.stock(cytosol, "laminin523_" + stage, U)
    for stage in ("er", "copii", "outbound", "golgi", "secreted")
)
assembly = LamininAssembly(beta=beta, gamma=gamma, alpha=alpha,
                           dimer=dimer, trimer=trimer).named("laminin523_assembly")
export = coat.Budding(cargo=trimer, capacity=coat.free, loaded=loaded,
                      outbound=outbound, arrived=golgi).named("laminin523_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=secreted).named("laminin523_secretion")
parts: tuple[Component, ...] = (BetaTwoAccess(available=beta), assembly, export, delivery)
# Only explicitly supplied chains enter this optional secretory cohort.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (alpha, gamma, dimer, trimer, loaded, outbound, golgi, secreted)
}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=dimer).named("bl_l02_laminin523_dimer_access"),
    SharedDemand(pool=gamma).named("bl_l02_laminin523_gamma_access"),
)
