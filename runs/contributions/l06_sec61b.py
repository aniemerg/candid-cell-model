"""Conditional TRC40-dependent SEC61B pulse. Compare VAMP2 insertion
and later SEC61G use at equal active dimers. Count each targeted beta
with TRC40 and one ATP until insertion. One beta per completed site.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l06_sec61g import partners
from runs.contributions.l11_bag6 import atpase, receptor
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class BetaInsertion(Component):
    source = (
        "P60468 PMID 32820719 SEC61 complex. PMC3198503 Sec61 beta "
        "binding to TRC40. Restrict to targeting-competent tails and "
        "assume upstream chaperone handoff complete. Borrow l11_bag6 "
        "one effective ATP per dimer. Pool hydrolysis, receptor engagement "
        "and return into 1 T at unit WRB-CAML. Assume 1 T loading and "
        "assembly at unit inputs. No compulsory route for all beta."
    )
    client: Stock = reads_amount(U)
    carrier: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    inserted: Stock = reads_amount(U)
    alpha: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    insertion = parameter(1 / (U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    load = cycle(rate=capture * client * carrier * atp,
                 per_cycle=[move(1, client, loaded), spend(1, carrier), spend(1, atp)])
    insert = cycle(rate=insertion * loaded * receptor,
                   per_cycle=[move(1, loaded, inserted), form(1, carrier), form(1, adp), form(1, pi)],
                   publish_extent=True)
    assemble = cycle(rate=binding * alpha * inserted,
                     per_cycle=[move(1, alpha, partners), spend(1, inserted)], publish_extent=True)


client, loaded, inserted, alpha = (
    cell.stock(cytosol, name, U) for name in (
        "targetable_sec61b", "sec61b_trc40_atp", "er_free_sec61b", "er_sec61a_trap_partner_sets",
    )
)
parts: tuple[Component, ...] = (
    BetaInsertion(client=client, carrier=atpase, loaded=loaded, receptor=receptor,
                  inserted=inserted, alpha=alpha, partners=partners, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (client, loaded, inserted, alpha)}
