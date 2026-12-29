"""Q9H4I3 PMID 38843396. Human TRABD localizes to outer membrane
and associates with MFN2, MIGA2 and PLD6. Test facilitation through
apposition alone. Leave GTPase kinetics unchanged. The TOM interaction
(PMID 40105103) does not specify a change in precursor transit.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l03_mfn2 import active, gtp, paired
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AssistedApposition(Component):
    source = (
        "Reserve one membrane equivalent each of TRABD, MIGA2 and "
        "PLD6 per effective tether, without assigning direct contacts "
        "or measured stoichiometry. Assume one T association at unit "
        "stocks and two T residence. At 1 U tether allow a second "
        "apposition route at the basal MFN2 rate. No PLD6 reaction "
        "or change to lipid composition inferred."
    )
    organizer: Stock = reads_amount(U)
    miga: Stock = reads_amount(U)
    pld: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    nucleotide: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    recruit = parameter(1 / (U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    contact = parameter(0.5 / (U * U * T), nonnegative=True)
    bind = cycle(rate=recruit * organizer * miga * pld,
                 per_cycle=[spend(1, organizer), spend(1, miga), spend(1, pld), form(1, tether)])
    split = cycle(rate=release * tether,
                  per_cycle=[spend(1, tether), form(1, organizer), form(1, miga), form(1, pld)])
    _loaded = free * nucleotide / (1 * U + nucleotide)
    dock = cycle(rate=contact * tether * _loaded * _loaded,
                 per_cycle=[spend(2, free), spend(2, nucleotide), form(1, pair)], publish_extent=True)


trabd, miga2, pld6, tether = (
    cell.stock(cytosol, "outer_membrane_" + name, U)
    for name in ("trabd", "miga2", "pld6", "trabd_apposition_set")
)
parts: tuple[Component, ...] = (
    AssistedApposition(organizer=trabd, miga=miga2, pld=pld6, tether=tether,
                       free=active, nucleotide=gtp, pair=paired),
)
# Closed membrane cohort. Vary TRABD with fixed partners to compare
# Parkin-accessible MFN2. Each shared pair withholds two copies until
# release of two GDP and Pi. Count each accessory free or in tether.
start: dict[Stock, Quantity] = {s: 0 * U for s in (trabd, miga2, pld6, tether)}
