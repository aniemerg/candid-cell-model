"""PAK3 site 3 phosphorylation and competition for neuronal PP2A.

PMID 12237306 identifies PAK3 and PAK1 as synapsin I Ser603 kinases.
PMC6763853 reports efficient in vitro PP2A reversal at sites 1 and 3.
Assume the same reaction on PAK3-marked site 3 as on the CaMKII mark.
Use one optional accessible cytosolic PP2A holoenzyme cohort. Regulatory
subunit unknown. Exclude nuclear and cardiac scaffold pools.

Compare site 1 persistence and hence actin availability as PAK3 changes
at equal CaMKI and PP2A. Resolve separate singly marked cohorts. Assume
unchanged bundling for isolated site 3 since combined site 2/3 data
cannot determine this rate. A bundle retains two ACTB units. Each
singly marked SYN1 retains one phosphate until mobile hydrolysis.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_camk1_syn1 import marked as one
from runs.contributions.l01_pak3 import active
from runs.contributions.l01_syn1 import syn
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SiteThree(Component):
    source = (
        "Borrow CaMKI rate and unmarked SYN1 bundle kinetics. "
        "Assume 1/T PP2A turnover at saturation with equal 1 U "
        "half-scales and two uses per T of mobile marks. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    phosphatase: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    third: Stock = reads_amount(U)
    actin: Stock = reads_amount(U)
    bundle: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    first_access = share(first, capacity=limit * first, grant=proportional)
    third_access = share(third, capacity=limit * third, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    turnover = parameter(1 / T, nonnegative=True)
    _reset = turnover * phosphatase / (1 * U + first + third)
    write = cycle(rate=transfer * enzyme * free * atp,
                  per_cycle=[move(1, free, third), move(1, atp, adp)], publish_extent=True)
    erase_one = cycle(rate=_reset * first, per_cycle=[move(1, first, free), form(1, pi)], publish_extent=True)
    erase_three = cycle(rate=_reset * third, per_cycle=[move(1, third, free), form(1, pi)], publish_extent=True)
    pair = cycle(rate=capture * third * actin * actin,
                 per_cycle=[move(1, third, bundle), spend(2, actin)])
    release = cycle(rate=off * bundle, per_cycle=[move(1, bundle, third), form(2, actin)])


pp2a = cell.stock(cytosol, "presynaptic_pp2a_holoenzyme", U)
third = cell.stock(cytosol, "syn1_pser603", U)
bundle = cell.stock(cytosol, "syn1_pser603_actb_bundle", U)
parts: tuple[Component, ...] = (
    SiteThree(enzyme=active, phosphatase=pp2a, free=syn, first=one, third=third,
              actin=filament, bundle=bundle, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(pp2a, 0 * U / T, source="Optional presynaptic PP2A pulse."),
    degradation(pp2a, 0.1 / T, source="Borrow B56A illustrative 10 T assembled lifetime."),
)
start: dict[Stock, Quantity] = {pp2a: 0 * U, third: 0 * U, bundle: 0 * U}
