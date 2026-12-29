"""Q7Z418 GO:0015269 and GO:0097623. TRESK regulation reviewed
in PMID 25366493 motivates calcineurin activation by dephosphorylation
and a PKA-dependent return. Represent one effective switch per K2P
dimer, omitting additional sites. Assume mobile AKAP5-derived enzyme
can reach this optional substrate. Reuse active kinase and ATP.

Supply surface-ready chain equivalents. Assume 1 T assembly at 1 U
chains, 1 T activation at 0.25 U phosphatase and 1 T reset at unit
kinase and ATP. At fixed outward drive, assume a fivefold higher open
fraction after dephosphorylation with 0.1/T K exit at 1 U activated.
This represents relative conductance, not measured current."""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from cellmodel import flow
from runs.contributions.l02_akap5 import mobile
from runs.contributions.l03_pkig import active
from runs.contributions.l10_nak import potassium_in, potassium_out, phosphate_c
from runs.contributions.l10_exchange import atp_c, adp_c


class TreskConductance(Component):
    source = __doc__
    chains: Stock = reads_amount(U)
    high: Stock = reads_amount(U)
    low: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    association = parameter(0.5 / (U * T), nonnegative=True)
    activation = parameter(4 / (U * T), nonnegative=True)
    reset = parameter(1 / (U * U * T), nonnegative=True)
    permeability = parameter(0.1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * chains * chains,
                     per_cycle=[spend(2, chains), form(1, high)])
    inhibit = cycle(rate=reset * kinase * high * atp,
                    per_cycle=[spend(1, high), spend(1, atp), form(1, low), form(1, adp)])
    restore = cycle(rate=activation * phosphatase * low,
                    per_cycle=[spend(1, low), form(1, high), form(1, pi)])
    leak = flow(source=inside, target=outside, rate=permeability * (high + low * 0.2) * inside,
                publish_total=True)


chains = cell.stock(cytosol, "tresk_chains", U)
high = cell.stock(cytosol, "tresk_dephosphorylated", U)
low = cell.stock(cytosol, "tresk_phosphorylated", U)
reaction = TreskConductance(
    chains=chains,
    high=high,
    low=low,
    kinase=active,
    phosphatase=mobile,
    atp=atp_c,
    adp=adp_c,
    pi=phosphate_c,
    inside=potassium_in,
    outside=potassium_out,
)
parts: tuple[Component, ...] = (reaction, )
start: dict[Stock, Quantity] = {
    chains: 0 * U,
    high: 0 * U,
    low: 0 * U,
}
