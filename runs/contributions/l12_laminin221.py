"""CPX-1773 roster P24043(1), P55268(1), P11047(1), ECO:0005547.

Borrow beta-gamma pairing before alpha capture from mammalian laminin-1
assembly (PMID 9294185) using the same equations as the 311 cohort. Omit
monomer secretion. Beta2-gamma1 dimers retain gamma1 even when alpha2
is scarce. Count each chain once through secretion and matrix retention.
Ignore renewal over the pulse.
"""

from cellmodel import Component, Quantity, Stock, T, U, parameter, proportional, reads_amount, share
from runs.contributions import l11_copii as coat
from runs.contributions.l01_laminin311 import LamininAssembly, gamma
from runs.contributions.l05_laminin211 import alpha
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LamininChainAccess(Component):
    source = (
        "Assume equal rates for homologous chain choices to isolate supply. "
        "Permit two unit-partner demands per T before allocation. Treat each "
        "trimer as one COPII cargo equivalent, borrowing the illustrative "
        "transit and secretion times of laminin-311."
    )
    alpha2: Stock = reads_amount(U)
    gamma1: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    alpha_access = share(alpha2, capacity=ceiling * alpha2, grant=proportional)
    gamma_access = share(gamma1, capacity=ceiling * gamma1, grant=proportional)


beta = cell.stock(cytosol, "er_lamb2", U)
dimer = cell.stock(cytosol, "er_lamb2_lamc1", U)
trimer, loaded, outbound, golgi, secreted = (
    cell.stock(cytosol, "laminin221_" + label, U)
    for label in ("er", "copii", "outbound", "golgi", "secreted")
)
access = LamininChainAccess(alpha2=alpha, gamma1=gamma)
assembly = LamininAssembly(
    beta=beta, gamma=gamma, alpha=alpha, dimer=dimer, trimer=trimer,
).named("laminin221_assembly")
transport = coat.Budding(
    cargo=trimer, capacity=coat.free, loaded=loaded, outbound=outbound, arrived=golgi,
).named("laminin221_export")
delivery = coat.SurfaceDelivery(arrived=golgi, exposed=secreted).named("laminin221_secretion")
parts: tuple[Component, ...] = (access, assembly, transport, delivery)
# Add the selected chain cohorts for the laminin-producing context.
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (beta, dimer, trimer, loaded, outbound, golgi, secreted)
}
