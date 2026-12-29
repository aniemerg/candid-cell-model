"""CPX-696 gives four copies each of PRMT5, WDR77 and CLNS1A.
PMIDs 23071334 and 21081503 support octameric enzyme core and pICln
adaptor. Resolve cytosolic core assembly using the nuclear grouping
and rates. Count site equivalents until all four adaptors are allotted.
Assume rapid redistribution among cores and count activity only in
fully allocated complexes. No direct WDR77:pICln contact required.

Compare equal supplemental PRMT5 and WDR77 with and without pICln
for SmD1 methylation and RIOK1 allocation. Track one PRMT5 per pair,
site or loaded site, two per half, four per free or RIOK1-associated
active complex. Baseline synthesis and loss are whole complexes.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_prmt5 as sm, l07_wdr77 as core
from runs.contributions.l05_cap import CapPartner
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MethylosomeAllocation(Component):
    source = "Assume 1 T conversion of loaded sites into complete methylosomes."
    loaded: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    rate_constant = parameter(0.25 / T, nonnegative=True)
    allocate = cycle(rate=rate_constant * loaded,
                     per_cycle=[spend(4, loaded), form(1, active)], publish_extent=True)


prmt5, wdr77, adaptor, pair, half, sites, loaded = (
    cell.stock(cytosol, name, U) for name in (
        "free_cytosolic_prmt5", "free_cytosolic_wdr77", "free_clns1a", "cytosolic_prmt5_wdr77",
        "cytosolic_prmt5_wdr77_half", "cytosolic_mep_sites", "picln_mep_sites",
    )
)
parts: tuple[Component, ...] = (
    core.MepAssociation(scaffold=prmt5, partner=wdr77, assembled=pair).named("cytosolic_mep_pair"),
    core.HalfAssembly(monomer=pair, dimer=half).named("cytosolic_mep_half"),
    core.OctamerCompletion(half=half, sites=sites).named("cytosolic_mep_sites"),
    # Assume same 1 T unit capture and 2 T residence as WDR77 pairing.
    CapPartner(cap=sites, partner=adaptor, occupied=loaded, association=1 / (U * T)).named("picln_mep"),
    MethylosomeAllocation(loaded=loaded, active=sm.enzyme),
    *(Access(pool=s).named("methylosome_access_" + s.key.replace(".", "_"))
      for s in (prmt5, wdr77, adaptor, pair, half, loaded)),
    *(synthesis(s, 0 * U / T, source="Optional cytosolic subunit supply.") for s in (prmt5, wdr77, adaptor)),
    *(degradation(s, 0.1 / T, source="Borrow 10 T PRMT5 lifetime.") for s in (prmt5, wdr77, adaptor)),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (prmt5, wdr77, adaptor, pair, half, sites, loaded)}
