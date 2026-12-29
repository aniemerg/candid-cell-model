"""Q8N9B8 RASGEF1A. Occupying RAP2A-GDP changes activity. NRAS is contested.

Yaman et al., FEBS J 276:4607 (2009, PMID 19645719) used purified
RasGEF1A/B and Ras family proteins. Exchange was stimulated on Rap2
only, with Rap2 Phe39 as the specificity residue. No action on Rap1
or the Ras subfamily. Ura et al., Clin Cancer Res 12:6611 (2006,
PMID 17121879) reported in vitro exchange on K-, H- and N-RAS and
higher Ras activity with exogenous RASGEF1A. UniProt lists both.

Treat RAP2A as the demonstrated substrate. A GDP-bound RAP2A held
on RASGEF1A reserves one GEF until it leaves or takes GTP. Keep
NRAS as a weak direct route by free GEF only, so RAP2A occupancy
withdraws GEF from it. No stable RASGEF1A-NRAS complex is counted,
since neither paper shows one. Set ras_exchange to zero for the
purified-protein reading.

Compare RAP2A-GTP, SPAR phosphate release, NRAS-GTP for SHOC2 and
remaining free GTP at equal RAP2A-GDP with and without a RASGEF1A
cohort. Each RAP2A and NRAS keeps one nucleotide. Each exchange
turns one free GTP into one free GDP. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_sipa1l1 import loaded, reset
from runs.contributions.l01_spred2 import gdp as nras_off
from runs.contributions.l07_shoc2 import nras
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RasGefOneExchange(Component):
    source = (
        "Q8N9B8 GO:0005085 IDA PMID 17121879, RHEA:19669 exchange. "
        "PMID 19645719 purified RasGEF1A Rap2 specificity. Neither is "
        "converted to U/T here. Borrow l06_rap2a PDZ-GEF1 unit encounter "
        "1/(U T), 2 T residence and 1/(U T) GTP transfer, lumping GDP "
        "release with loading. Assume NRAS exchange at 5% of the SOS1 "
        "unit scale 1/(U^2 T) as a contested, replaceable value. Assume "
        "the cytosolic cohort reaches the membrane RAP2A and NRAS pools "
        "that the owners lump into cytosol. Hydrolysis stays with the "
        "existing SPAR, NF1, RASA1 and intrinsic routes."
    )
    gef: Stock = reads_amount(U)
    off: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    on: Stock = reads_amount(U)
    ras_off: Stock = reads_amount(U)
    ras_on: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    displaced: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    ras_exchange = parameter(0.05 / (U * U * T), nonnegative=True)
    encounter = cycle(rate=binding * gef * off,
                      per_cycle=[move(1, off, held), spend(1, gef)])
    detach = cycle(rate=departure * held,
                   per_cycle=[move(1, held, off), form(1, gef)])
    load = cycle(rate=transfer * held * donor,
                 per_cycle=[move(1, held, on), form(1, gef), move(1, donor, displaced)],
                 publish_extent=True)
    # The GEF is retained. Only the free cohort is counted as available.
    ras_load = cycle(rate=ras_exchange * gef * ras_off * donor,
                     per_cycle=[move(1, ras_off, ras_on), move(1, donor, displaced)],
                     publish_extent=True)


free = cell.stock(cytosol, "free_rasgef1a", U)
held = cell.stock(cytosol, "rasgef1a_rap2a_gdp", U)
exchange = RasGefOneExchange(
    gef=free, off=reset, held=held, on=loaded, ras_off=nras_off, ras_on=nras,
    donor=gtp, displaced=gdp,
).named("l08_rasgef1a_exchange")
# No translation of RASGEF1A is modeled. Ura et al. found expression
# raised in one tumor type, so abundance is an explicit input. The
# effective supply absorbs transcription, translation and folding.
supply = synthesis(free, 0 * U / T, source="Optional RASGEF1A cohort. Zero is a default, not a measurement.")
loss = degradation(free, 0.1 / T, source="Assume 10 T free lifetime as for SOS1. Held GEF is protected.")
parts: tuple[Component, ...] = (
    exchange,
    Access(pool=free).named("l08_rasgef1a_access"),
    supply,
    loss,
)
start: dict[Stock, Quantity] = {free: 0 * U, held: 0 * U}
