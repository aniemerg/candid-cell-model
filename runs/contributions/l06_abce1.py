"""Start only with explicitly identified non-stop complexes, never infer
a lesion from occupancy. Vary ABCE1 and follow l06_rqc capture. Each
particle contributes one chain and one ribosome set to the rescue balance.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions import l04_dis3l as ex
from runs.contributions.l03_angel1 import active as angel1
from runs.contributions.l05_ski7 import assembled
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
    message: Stock = reads_amount(U)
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
                  per_cycle=[move(1, loaded, client), form(1, message), form(1, enzyme), form(1, pelo),
                             form(1, adp), form(1, pi)], publish_extent=True)


initial, exposed, spent, loaded, pelo, active = (
    cell.stock(cytosol, name, U) for name in (
        "nonstop_80s_pelo_hbs1l1_gtp", "nonstop_80s_pelo", "hbs1l1_gdp",
        "nonstop_80s_pelo_abce1_atp", "free_pelo", "active_abce1",
    )
)
released = cell.stock(cytosol, "released_cytosolic_nonstop_message", U)
rescue = NonstopRescue(initial=initial, exposed=exposed, spent=spent, enzyme=active,
                       loaded=loaded, pelo=pelo, client=waiting, message=released, atp=atp_c, adp=adp_c, pi=phosphate_c)
supply = synthesis(active, 0.05 * U / T, source="Assume balanced idle abundance of 1 U.")
loss = degradation(active, 0.05 / T, source="Assume 20 T free ABCE1 lifetime.")
parts: tuple[Component, ...] = (rescue, supply, loss)
start: dict[Stock, Quantity] = {
    initial: 0 * U, exposed: 0 * U, spent: 0 * U, loaded: 0 * U, pelo: 0 * U, active: 1 * U,
}


class NonstopDecay(Component):
    source = (
        "UPB-Q15477-Q9UNK9, PMID 40441874. Human reporter stabilization "
        "supports ANGEL1-sensitive nonstop decay. Assume the accessible "
        "cytosolic fraction facilitates SKI7 delivery, without assigning "
        "an RNA chemical step to ANGEL1 or inferring direct SKIC2 binding. "
        "Resolve capped messages only after rescue. The ordering is a "
        "hypothesis. Borrow SKI7 unit midpoints, single ATP opening and "
        "0.125/T service, with assumed half basal and half inducible."
    )
    regulator: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    caps: Stock = reads_amount(U)
    bodies: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(0.125 / T, nonnegative=True)
    basal = parameter(0.5, within=(0, 1))
    _access = basal + (1 - basal) * regulator / (1 * U + regulator)
    digest = cycle(
        rate=activity * _access * enzyme * message / (1 * U + message) * atp / (1 * U + atp),
        per_cycle=[move(1, message, bodies), form(1, caps), move(1, atp, adp), form(1, pi)],
        publish_extent=True,
    )


# At equal rescue compare released RNA and DcpS substrates across
# ANGEL1 pulses. Split extent equals remaining RNA plus digest extent
# for a zero initial released pool. Vacant 80S never use this path.
decay = NonstopDecay(regulator=angel1, enzyme=assembled, message=released,
                     caps=ex.cyt.caps, bodies=ex.bodies, atp=atp_c, adp=adp_c, pi=phosphate_c)
parts += (decay,)
start[released] = 0 * U
