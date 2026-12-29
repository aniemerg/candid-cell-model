"""Q8NCD3. PMID 21478274 supports a single CENP-A:H4 heterodimer
per HJURP contact. PMID 23771058 supports dimeric human HJURP
during deposition. Select a fully loaded dimer and assume one
such dimer per l07_mis18 renewal unit. Pool import and histone
pairing. Use only a residual soluble H4 cohort available at G1
entry, with both N termini eligible and their labels unresolved.
No assumption of continued S-phase transcription in early G1.

With preloaded Mis18 cargo set to zero, compare limited and
available HJURP. Follow H4 delivery to bulk K20 sites and CENP-A
delivery to licensed centromeres. Count one H4 and one CENP-A per
pair or single loaded chaperone, two of each per cargo and per
deposition. Count HJURP in free, single, twice cargo and released
pools. Conserve CENP-A and HJURP inputs over this loading window.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_mis18 import cargo
from runs.contributions.l07_naa40 import modified, protein
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CenpaPair(Component):
    source = "Borrow 1/(U T) pairing from HIRA handoff at unit substrate, rapid import."
    variant: Stock = reads_amount(U)
    h4: Stock = reads_amount(U)
    pair: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    join = cycle(rate=association * variant * h4,
                 per_cycle=[move(1, variant, pair), spend(1, h4)])


class HjurpLoading(NucleosomeContact):
    source = "Assume 1/(U T) binding and 2 T residence before dimerization."


class CargoCompletion(Component):
    source = "Assume stable fully loaded dimer over pulse. Borrow GMNC 1/(U T) pair formation."
    loaded: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * loaded * loaded,
                     per_cycle=[spend(2, loaded), form(1, complete)], publish_extent=True)


cenpa, pair, hjurp, loaded = (
    cell.stock(nucleus, name, U) for name in
    ("available_cenpa", "soluble_cenpa_h4", "available_hjurp", "single_loaded_hjurp")
)
parts: tuple[Component, ...] = (
    CenpaPair(variant=cenpa, h4=protein, pair=pair).named("cenpa_h4_pairing"),
    CenpaPair(variant=cenpa, h4=modified, pair=pair).named("cenpa_nac_h4_pairing"),
    HjurpLoading(reader=hjurp, free=pair, bound=loaded),
    CargoCompletion(loaded=loaded, complete=cargo),
    RemodelerAccess(pool=cenpa).named("free_cenpa_access"),
    RemodelerAccess(pool=loaded).named("single_hjurp_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (cenpa, pair, hjurp, loaded)}
