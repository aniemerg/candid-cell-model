"""Q13563 GO:0005248 and GO:0005249. Native mouse collecting duct
cilia (PMC5812715) gave K:Na permeability 2.4:1, with little Ca
permeation. Borrow the ratio for a ciliated cohort, omitting calcium.
Assume homotetramers assembled from supplied PKD2 chain equivalents
at the cilium. Use a first-order completion delay with four chains
charged per channel. Assume rapid mixing with the common ion pools.

At fixed voltage between K and Na reversal potentials assume equal
driving-force magnitudes and unit opening and closing rates per T.
Use a weak Na flux scale of 0.05/T at 1 U open to expose competition
with the Na/K pump. Neither concentrations nor voltages are predicted."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.nuclear_inventory import cell
from cellmodel import flow
from runs.contributions.l08_dynein2 import cilium
from runs.contributions.l10_nak import sodium_in, sodium_out, potassium_in, potassium_out


class CiliaryPolycystin(Component):
    source = __doc__
    chains: Stock = reads_amount(U)
    closed: Stock = reads_amount(U)
    opened: Stock = reads_amount(U)
    na_in: Stock = reads_amount(U)
    na_out: Stock = reads_amount(U)
    k_in: Stock = reads_amount(U)
    k_out: Stock = reads_amount(U)
    completion = parameter(0.25 / T, nonnegative=True)
    opening = parameter(1 / T, nonnegative=True)
    closing = parameter(1 / T, nonnegative=True)
    sodium = parameter(0.05 / (U * T), nonnegative=True)
    ratio = parameter(2.4, nonnegative=True)
    assemble = cycle(rate=completion * chains, per_cycle=[spend(4, chains), form(1, closed)])
    activate = flow(source=closed, target=opened, rate=opening * closed)
    deactivate = flow(source=opened, target=closed, rate=closing * opened)
    influx = flow(source=na_out, target=na_in, rate=sodium * opened * na_out, publish_total=True)
    efflux = flow(source=k_in, target=k_out, rate=ratio * sodium * opened * k_in, publish_total=True)


chains = cell.stock(cilium, "pkd2_chains", U)
closed = cell.stock(cilium, "pkd2_closed", U)
opened = cell.stock(cilium, "pkd2_open", U)
reaction = CiliaryPolycystin(
    chains=chains,
    closed=closed,
    opened=opened,
    na_in=sodium_in,
    na_out=sodium_out,
    k_in=potassium_in,
    k_out=potassium_out,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    chains: 0 * U,
    closed: 0 * U,
    opened: 0 * U,
}
