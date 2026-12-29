"""Q9UPN4 with O94986. PMID 26297806, HeLa and U2OS S phase, pairs
each centrosomal microcephaly protein with a satellite partner. CEP152
associates with CEP131, and CEP131 is needed for centrosomal CEP152
and for centriole duplication, while CDK5RAP2 stays upstream. The
record's PMIDs 24613305 and 21983783 support the association and the
satellite residence of CEP131. They set no rate here.

Carry free CEP152 on satellite-accessible CEP131 to CEP63-positive
parent sites. This is a second, carrier-limited arrival beside basal
capture in l01_cep152 and the CDK5RAP2 increment in l12_cep72. The
transit stock holds one CEP131 and one CEP152. Delivery returns the
CEP131 and leaves the CEP152 in the existing occupied parent state,
which ordinary growth returns to the free pool.

CEP131 in transit is unavailable to PCM1-BBS4 retention (l12_cep131)
and PCNT core delivery (l01_pcnt_cep131). CEP152 in transit is
unavailable to deuterosome initiation (l02_ccdc78). Vary CEP131 at
fixed CEP152 and parent sites, then compare parental and deuterosome
completion and BBS4 retention. With no mobile CEP131 the route is off.
PMID 21983783 reports centriole amplification after acute CEP131
loss. The sign of a centriole-count change is not inferred here.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cep152 import cep152, occupied, site
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_cep131 import mobile
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteCarriage(Component):
    source = (
        "PMID 26297806 gives direction and dependence, no kinetics. "
        "Assumed: one CEP152 per CEP131 carrier, loading 1/(U T) and "
        "2 T residence borrowed from the CCDC14 and CEP72 satellite "
        "steps, handoff 1/(U T) matching basal parental capture. "
        "PCM1, motors and tracks are permissive and lumped into the "
        "handoff. CDK2 recruitment downstream is not represented."
    )
    carrier: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    transit: Stock = reads_amount(U)
    parent: Stock = reads_amount(U)
    growing: Stock = reads_amount(U)
    load = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    handoff = parameter(1 / (U * T), nonnegative=True)
    pick = cycle(rate=load * carrier * cargo,
                 per_cycle=[move(1, cargo, transit), spend(1, carrier)])
    drop = cycle(rate=escape * transit,
                 per_cycle=[move(1, transit, cargo), form(1, carrier)])
    deliver = cycle(rate=handoff * transit * parent,
                    per_cycle=[move(1, parent, growing), spend(1, transit), form(1, carrier)],
                    publish_extent=True)


transit = cell.stock(cytosol, "satellite_cep131_cep152", U)
parts: tuple[Component, ...] = (
    Access(pool=transit).named("l01_cep131_cep152_transit_access"),
    SatelliteCarriage(carrier=mobile, cargo=cep152, transit=transit, parent=site,
                      growing=occupied).named("l01_cep131_cep152_carriage"),
)
start: dict[Stock, Quantity] = {transit: 0 * U}
