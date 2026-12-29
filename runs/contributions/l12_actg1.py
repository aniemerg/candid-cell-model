"""P63261 RHEA:13065, PMID 29581253. Processed gamma-actin uses
the same NAA80 and donor as ACTB. Resolve a finite gamma cohort on
preexisting ends. Preserve isoform identity through disassembly.
PMID 9649308 supports profilin-assisted exchange on beta/gamma-actin.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount
from runs.contributions.l01_naa80 import coa, donor, enzyme
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GammaActin(Component):
    source = (
        "Track the NAA80-dependent subset only. Assume ADP-loaded input. "
        "Borrow l01_naa80 transfer and destinations 0.6/T addition and "
        "0.1/T basal return. Assume 1/T exchange at 1 U ATP with abundant "
        "profilin. Lump hydrolysis and Pi release at 1/T after incorporation. "
        "Buffer water, Mg and protons. No additional ACTB monomer."
    )
    acetylase: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    young: Stock = reads_amount(U)
    aged: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / (U * T), nonnegative=True)
    growth = parameter(0.6 / T, nonnegative=True)
    hydrolysis = parameter(1 / T, nonnegative=True)
    loss = parameter(0.1 / T, nonnegative=True)
    mature = cycle(rate=transfer * acetylase * precursor * donor,
                   per_cycle=[move(1, precursor, resting), move(1, donor, coa)])
    reload = cycle(rate=exchange * resting * atp,
                   per_cycle=[move(1, resting, loaded), move(1, atp, adp)])
    insert = flow(source=loaded, target=young, rate=growth * loaded)
    age = cycle(rate=hydrolysis * young,
                per_cycle=[move(1, young, aged), form(1, pi)], publish_extent=True)
    detach = flow(source=aged, target=resting, rate=loss * aged)


precursor, resting, loaded, young, aged = (
    cell.stock(cytosol, name, U) for name in (
        "actg1_processed_adp", "actg1_mature_adp", "actg1_mature_atp",
        "filament_actg1_atp", "filament_actg1_adp",
    )
)
reaction = GammaActin(acetylase=enzyme, precursor=precursor, donor=donor, coa=coa,
                      resting=resting, loaded=loaded, young=young, aged=aged,
                      atp=atp_c, adp=adp_c, pi=phosphate_c)
parts: tuple[Component, ...] = (reaction,)
# Sum all five states for ACTG1 and bound adenylate. Each mature state
# also holds one acetyl group. A cycle releases one free ADP and Pi.
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, resting, loaded, young, aged)}
