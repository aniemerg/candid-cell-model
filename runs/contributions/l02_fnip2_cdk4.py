"""Q9P278, PMID 27353360. Does cytosolic FNIP2 prolong kinase occupancy?

Association with CDK4, CDC37 and HSP90 plus HSP90 ATPase slowing
motivates a conditional FNIP2 pass on the CDK4-loaded dimer. Assume
co-occupancy, not a direct kinase contact. Only available cytosolic
FNIP2 can join, excluding molecules already in lysosomal FLCN GAP.
Compare cyclin D capture and GAP supply as CDK4 input changes at
matched FNIP2. Include one CDC37, CDK4, FNIP2 and HSP90 dimer in
each slow intermediate. Return all helpers after one effective ATP.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_cdc37 import engaged, primed, empty, released, atp_c, adp_c, phosphate_c
from runs.contributions.l02_fnip2 import helper
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class FnipKinaseCycle(Component):
    source = "Borrow FLCN unit capture and half-speed ATP step. Assume no change in productive yield."
    loaded: Stock = reads_amount(U)
    regulator: Stock = reads_amount(U)
    slow: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    escort: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.5 / (U * T), nonnegative=True)
    dock = cycle(rate=on * regulator * loaded,
                 per_cycle=[move(1, loaded, slow), spend(1, regulator)])
    release = cycle(rate=turnover * slow * atp,
                    per_cycle=[move(1, slow, kinase), form(1, regulator), form(1, escort),
                               form(1, dimer), move(1, atp, adp), form(1, pi)], publish_extent=True)


slow = cell.stock(cytosol, "fnip2_hsp90_cdc37_cdk4", U)
parts: tuple[Component, ...] = (
    Access(pool=engaged).named("cdk4_hsp90_access"),
    Access(pool=helper).named("cytosolic_fnip2_access"),
    FnipKinaseCycle(loaded=engaged, regulator=helper, slow=slow, kinase=released,
                    escort=primed, dimer=empty, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {slow: 0 * U}
