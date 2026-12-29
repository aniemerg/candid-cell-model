"""OPM-O75385-Q16543. Can ULK1 change availability of HSP90 dimers?

PMID 28073914 in vitro and cellular evidence supports direct CDC37
Ser339 phosphorylation and impaired client recruitment. Use released
active ULK1, with no additional scaffold requirement asserted. Select
an initially Ser13-primed long-lived cohort. Treat Ser339 marking
as exclusion from new client capture for the pulse, an upper bound.
No change in existing complexes or assumed client degradation.

PMC5373496 human CDK4 complex supports one CDC37 and one client
per HSP90 dimer. Transfer that stoichiometry to HSP90AA1. Follow
one optional cytosolic client pass only, without presuming successful
kinase activation, cyclin binding or nuclear delivery. Niu hepatocyte
total 62800 copies (PMID 35579278) does not specify primed CDC37.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l09_ulk import kinase
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_fkbp8 import empty
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KinaseClientPass(Component):
    source = (
        "Borrow ULK1 unit transfer and RPAP3 unit encounter scales. "
        "Allow two primed pools/T before allocation. Use one effective "
        "ATP per pass at the l12_hsp90 scale, leaving second site "
        "and additional remodeling cycles unresolved."
    )
    ulk: Stock = reads_amount(U)
    helper: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    modification = parameter(1 / (U * U * T), nonnegative=True)
    binding = parameter(1 / (U * T), nonnegative=True)
    recruitment = parameter(1 / (U * T), nonnegative=True)
    processing = parameter(1 / (U * T), nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(helper, capacity=ceiling * helper, grant=proportional)
    mark = cycle(rate=modification * ulk * helper * atp,
                 per_cycle=[move(1, helper, marked), move(1, atp, adp)], publish_extent=True)
    capture = cycle(rate=binding * helper * client,
                    per_cycle=[move(1, client, pair), spend(1, helper)])
    recruit = cycle(rate=recruitment * pair * dimer,
                    per_cycle=[move(1, pair, engaged), spend(1, dimer)], publish_extent=True)
    leave = cycle(rate=processing * engaged * atp,
                  per_cycle=[move(1, engaged, released), form(1, dimer), form(1, helper),
                             move(1, atp, adp), form(1, pi)], publish_extent=True)


primed, marked, client, pair, engaged, released = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "cdc37_ps13", "cdc37_ps13_ps339", "cdk4_chaperone_client", "cdc37_cdk4",
        "hsp90aa1_cdc37_cdk4", "cdk4_after_chaperone",
    )
)
parts: tuple[Component, ...] = (
    KinaseClientPass(ulk=kinase, helper=primed, marked=marked, client=client, pair=pair,
                     dimer=empty, engaged=engaged, released=released, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
# Compare FKBP8 or RPAP3 capture across ULK1 pulses. Primed + marked
# + pair + engaged is fixed. Add two HSP90AA1 per engaged client.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
