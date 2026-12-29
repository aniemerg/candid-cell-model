"""PMID 24421332. Human-cell Talpid3 associates with CP110 and
promotes dispersal of centriolar satellites before vesicle maturation.
Represent the distal Talpid3 pulse as a localization cue. No Rab8
exchange activity attributed to the scaffold.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_c2cd3_capture import slots
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SatelliteDispersal(Component):
    source = (
        "Assume only vacant proximal PCM1 sites redistribute. Cargo "
        "must first leave via its existing pathway. Match the C2CD3 "
        "release time of 1 T at unit distal Talpid3. Treat redistribution "
        "as persistent over early ciliogenesis and Talpid3 as stable."
    )
    distal: Stock = reads_amount(U)
    local: Stock = reads_amount(U)
    remote: Stock = reads_amount(U)
    clearing = parameter(1 / (U * T), nonnegative=True)
    disperse = flow(source=local, target=remote, rate=clearing * distal * local,
                    publish_total=True)


distal = cell.stock(cytosol, "distal_centriolar_talpid3", U)
remote = cell.stock(cytosol, "dispersed_pcm1_sites", U)
# Owner's one policy for the dispersed pool. FOR20-promoted return
# (l01_cep20_pcm1), basal clustering and loss (l06_pcm1_supply) all draw
# on it. Illustrative proportional grants under 2/T pool turnovers.
parts: tuple[Component, ...] = (
    SatelliteDispersal(distal=distal, local=slots, remote=remote),
    Access(pool=remote).named("dispersed_pcm1_access"),
)
# Compare mother-site capture at fixed C2CD3 and microtubules. Count
# remote with local and sites held by C2CD3, OFD1 and the DZIP1 route.
start: dict[Stock, Quantity] = {distal: 0 * U, remote: 0 * U}
