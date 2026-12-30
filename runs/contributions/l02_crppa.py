"""Activate ribitol phosphate for the shared dystroglycan linker.

A4D126 4180-1 and RHEA:12456. PMID 27194101 (human cell and
recombinant studies) supports ISPD production of CDP-ribitol for FKTN
and FKRP. PMC8192872 supports redundant SLC35A1/A4 delivery in HEK293
cells. Use the 1:1 CDP exchange in R-HSA-9940804 as a curated
assumption. Distinguish this counterion from the CMP released by
FKTN and FKRP. No luminal CDP regeneration in this pulse.
Q96G79 RHEA:71579, PMID 34015330. For SLC35A4, represent a finite
inward cycle with saturable loading on both faces. No inference of
equal maximal rates across carriers. Keep SLC35A1 in its dilute regime.
"""
from runs.oligomerization import homomer
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, move, parameter,
    reads_amount, spend,
)
from runs.contributions.l12_sgpl1 import ctp
from runs.contributions.l05_dtd1 import ppi
from runs.contributions.l03_dystroglycan import golgi_stock, ribitol
from runs.contributions.l06_st6galnac2 import carrier
from runs.contributions.l10_srd5a3 import cdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RibitolSupply(Component):
    source = (
        "R-HSA-9940844. One PPi per activation by assembled CRPPA dimer. "
        "Match earlier 1/T delivery at 1 U of each carrier and 2 U CDP. "
        "Assume low SLC35A1 occupancy "
        "by CMP-Neu5Ac. Carrier competition unresolved at saturation. "
        "Use the cytosolic CTP allocation of 2 pools per T in l03_slc25a36."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    activated: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    a1: Stock = reads_amount(U)
    a4: Stock = reads_amount(U)
    counter: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * U * T), nonnegative=True)
    uptake = parameter(0.25 / (U * U * T), nonnegative=True)
    # Match 0.5 U/T A4 flux at 1 U cytosolic donor, 2 U luminal
    # CDP and 1 U A4. Independent half scales are those pulse sizes.
    maximum = parameter(2 / T, nonnegative=True)
    donor_half = parameter(1 * U, within=(0.001, 1000))
    cdp_half = parameter(2 * U, within=(0.001, 1000))
    activate = cycle(rate=efficiency * enzyme * substrate * donor,
                     per_cycle=[spend(1, substrate), spend(1, donor),
                                form(1, activated), form(1, released)])
    transport = cycle(rate=uptake * a1 * activated * counter,
                      per_cycle=[move(1, activated, lumen), move(1, counter, returned)],
                      publish_extent=True)
    exchange_a4 = cycle(
        rate=maximum * a4 * activated / (donor_half + activated) * counter / (cdp_half + counter),
        per_cycle=[move(1, activated, lumen), move(1, counter, returned)],
        publish_extent=True,
    )


enzyme = cell.stock(cytosol, "active_crppa", U)
substrate = cell.stock(cytosol, "ribitol_5_phosphate", U)
activated = cell.stock(cytosol, "cdp_ribitol", U)
counter = golgi_stock("cdp")
a4 = golgi_stock("active_slc35a4")
route = RibitolSupply(enzyme=enzyme, substrate=substrate, donor=ctp, released=ppi,
                      activated=activated, lumen=ribitol, a1=carrier, a4=a4,
                      counter=counter, returned=cdp)
# CRPPA forms a 2-chain enzyme. Mature CRPPA counts assembled chain equivalents.
# Route the old supply through unassembled chains. Initial mature amount
# and its loss are unchanged. The lag and subsequent yield may differ.
crppa_assembly = homomer(
    "CRPPA", cytosol, enzyme, ((1, 1, 2),),
    particles=False, association=1 / (U * T),
    dissociation=0.1 / T, occupancy=0 / U, loss=0.05 / T,
    source=("UniProtKB A4D126 (CRPPA), RHEA:12456. "
            "Assembly steps, precursor turnover and rates are assumed."),
)
supply = synthesis(crppa_assembly.chain, 0.05 * U / T, source="Assumed steady supply at 1 U.")
loss = degradation(enzyme, 0.05 / T, source="Borrow l03_dystroglycan lifetime of 20 T.")
parts: tuple[Component, ...] = (
    route, supply, loss,
    synthesis(a4, 0.05 * U / T, source="Assume steady insertion at 1 U."),
    degradation(a4, 0.05 / T, source="Borrow the CRPPA 20 T lifetime."),
)
# Withhold preloaded Golgi CDP-ribitol. Compare linker extension at
# fixed activated donor and variable CDP, one returned per import.
start: dict[Stock, Quantity] = {
    enzyme: 1 * U, substrate: 0 * U, activated: 0 * U, counter: 2 * U, a4: 1 * U,
}
parts = (*parts, *crppa_assembly.parts)
start.update(crppa_assembly.start)


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=counter).named("bl_l02_crppa_counter_access"),
)
