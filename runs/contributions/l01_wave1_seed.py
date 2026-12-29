"""R-HSA-2029466. A WAVE1-loaded seed samples the mother filament.

Select the RAC1-GTP:CYFIP1:WAVE1 cohort released from translational
repression, distinct from RAC3-driven recruitment. Assume permissive
activation, one effective cargo ACTB per Arp2/3 seed and buffered ATP.
A seed occupies the WRC until dissociation or commitment (PMID 15040784).
Only after commitment can ordinary l01_arp daughter extension follow.

Compare early RAC1 recovery and branch growth at equal CYFIP1 switch
inputs with varying preexisting filament. Each seed contains one WRC,
RAC1-GTP, ACTB and Arp2/3. The landed seed also holds one preexisting
filament subunit. Return that footprint plus just one new polymer unit.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l01_arp as arp
from runs.contributions.l06_cyfip1 import bound
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell


class SeedLanding(Component):
    source = (
        "Assume loading in 1 T at unit partner amounts, 2 T residence "
        "as for RAC1-WRC and l01_arp landing 0.7/(U T) with escape "
        "0.3/T. Assume 1 T commitment and unchanged RAC1 nucleotide."
    )
    activator: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    monomer: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    seed: Stock = reads_amount(U)
    landed: Stock = reads_amount(U)
    assemble = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    dock = parameter(0.7 / (U * T), nonnegative=True)
    release = parameter(0.3 / T, nonnegative=True)
    mature = parameter(1 / T, nonnegative=True)
    load = cycle(rate=assemble * activator * free * monomer,
                 per_cycle=[move(1, activator, seed), spend(1, free), spend(1, monomer)])
    unload = cycle(rate=off * seed,
                   per_cycle=[move(1, seed, activator), form(1, free), form(1, monomer)])
    land = cycle(rate=dock * seed * polymer, per_cycle=[move(1, seed, landed), spend(1, polymer)])
    detach = cycle(rate=release * landed, per_cycle=[move(1, landed, seed), form(1, polymer)])
    commit = cycle(rate=mature * landed, publish_extent=True,
                   per_cycle=[move(1, landed, recruited), form(1, activator), form(2, polymer)])


seed = cell.stock(cytosol, "rac1_wave1_actb_arp_seed", U)
landed = cell.stock(cytosol, "rac1_wave1_actb_arp_mother", U)
parts: tuple[Component, ...] = (
    SeedLanding(activator=bound, free=arp.free, recruited=arp.bound, monomer=actb_protein,
                polymer=arp.filament, seed=seed, landed=landed),
    Access(pool=bound).named("rac1_wave1_switch_access"),
    Access(pool=seed).named("rac1_wave1_seed_access"),
    Access(pool=landed).named("rac1_wave1_mother_access"),
)
start: dict[Stock, Quantity] = {seed: 0 * U, landed: 0 * U}
