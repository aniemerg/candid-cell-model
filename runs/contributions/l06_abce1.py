"""Start only with explicitly identified non-stop complexes, never infer
a lesion from occupancy. Vary ABCE1 and follow l06_rqc capture. Each
particle contributes one chain and one ribosome set to the rescue balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_splitting import waiting
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NonstopRescue(Component):
    source = (
        "Reactome 99 R-HSA-9954919, PMID 22358840. Resolve HBS1L-1 "
        "GTP hydrolysis and departure before ABCE1 recruitment. Assume "
        "one effective ATP debit per completed rescue, without inferring "
        "nucleotide occupancy of both ABCE1 sites. Pool ABCE1 departure "
        "from 40S into splitting and reserve that 40S with the 60S client "
        "as in l06_splitting. Use one T per transition at unit inputs "
        "and two unit requests/T including free ABCE1 loss."
    )
    initial: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    pelo: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    hydrolysis = parameter(1 / T, nonnegative=True)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    splitting = parameter(1 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    depart = cycle(rate=hydrolysis * initial,
                   per_cycle=[move(1, initial, exposed), form(1, spent), form(1, pi)])
    engage = cycle(rate=binding * exposed * enzyme * atp,
                   per_cycle=[move(1, exposed, loaded), spend(1, enzyme), spend(1, atp)])
    split = cycle(rate=splitting * loaded,
                  per_cycle=[move(1, loaded, client), form(1, enzyme), form(1, pelo),
                             form(1, adp), form(1, pi)], publish_extent=True)


initial, exposed, spent, loaded, pelo, active = (
    cell.stock(cytosol, name, U) for name in (
        "nonstop_80s_pelo_hbs1l1_gtp", "nonstop_80s_pelo", "hbs1l1_gdp",
        "nonstop_80s_pelo_abce1_atp", "free_pelo", "active_abce1",
    )
)
rescue = NonstopRescue(initial=initial, exposed=exposed, spent=spent, enzyme=active,
                       loaded=loaded, pelo=pelo, client=waiting, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced idle abundance of 1 U.")
loss = degradation(active, 0.05 / T, source="Assume 20 T free ABCE1 lifetime.")
parts: tuple[Component, ...] = (rescue, supply, loss)
start: dict[Stock, Quantity] = {
    initial: 0 * U, exposed: 0 * U, spent: 0 * U, loaded: 0 * U, pelo: 0 * U, active: 1 * U,
}
