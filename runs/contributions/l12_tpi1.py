"""P60174 GO:0004807 RHEA:18585. PMC1794347, spectroscopy of
enzyme-bound trioses distinguishes bound populations from the aqueous
equilibrium. Model free triose phosphates only. Approximate the DHAP
bias by a replaceable 20:1 amount ratio, not a cellular concentration
measurement. Both sides retain all three carbons and one phosphate.
"""

from runs.oligomerization import homomer
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs.contributions.l10_fbp2 import gap, dhap
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class TrioseExchange(Component):
    source = (
        "Assume dilute reversible kinetics with about 0.24 T relaxation "
        "at unit enzyme, faster than reference aldolase. Leave room for "
        "GAPDH and GPD1 consumption with a shared 8/T turnover ceiling "
        "on each substrate. External drains can reverse the net flux."
    )
    enzyme: Stock = reads_amount(U)
    ketone: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    ceiling = parameter(8 / T, nonnegative=True)
    ketone_access = share(ketone, capacity=ceiling * ketone, grant=proportional)
    aldehyde_access = share(aldehyde, capacity=ceiling * aldehyde, grant=proportional)
    forward = parameter(0.2 / (U * T), nonnegative=True)
    bias = parameter(20, nonnegative=True)
    to_gap = flow(source=ketone, target=aldehyde,
                  rate=forward * enzyme * ketone, publish_total=True)
    to_dhap = flow(source=aldehyde, target=ketone,
                   rate=bias * forward * enzyme * aldehyde, publish_total=True)


enzyme = cell.stock(cytosol, "active_tpi1_dimer", U)
exchange = TrioseExchange(enzyme=enzyme, ketone=dhap, aldehyde=gap)
# TPI1 forms a 2-chain enzyme. Mature TPI1 counts particles.
# Scale the nominal particle supply by its number of chains.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
tpi1_assembly = homomer(
    "TPI1", cytosol, enzyme, ((1, 1, 2),),
    particles=True, association=1 / (U * T),
    dissociation=0.05 / T, occupancy=0 / U, loss=0.025 / T,
    source=("UniProtKB P60174 (TPI1), RHEA:18585. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(tpi1_assembly.chain, 2 * (0.05 * U / T), source="Assume balanced active dimer delivery at 1 U.")
loss = degradation(enzyme, 0.05 / T, source="Assume 20 T lifetime, slow against triose exchange.")
parts: tuple[Component, ...] = (exchange, supply, loss)
start: dict[Stock, Quantity] = {enzyme: 1 * U}
parts = (*parts, *tpi1_assembly.parts)
start.update(tpi1_assembly.start)
