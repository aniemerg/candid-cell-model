"""First passage of an added, processed but unacetylated ACTB cohort.

The common monomer pool represents mature actin after modification. After
incorporation both routes lose modification identity, so no repeated
acetylation of recycled material. The experiment isolates elongation and
does not extrapolate a steady-state F/G ratio or differential disassembly.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional,
    reads_amount, share, spend,
)
from runs.contributions.destinations import filament
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import actb_protein, cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ActinAcetylation(Component):
    source = (
        "R03 Q93015 IDA 593668 and 593691, cytosolic NAA80. Assume one "
        "acetyl-CoA per processed N-terminus, proton implicit. Unsaturated "
        "encounter approximation, synthetic 1/T conversion at 1 U each of "
        "enzyme and donor. Supply balances loss at 1 U enzyme "
        "at the reference start. No measured kcat inferred."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    sharing = share(substrate, capacity=limit * substrate, grant=proportional)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    modify = cycle(
        rate=transfer * enzyme * donor * substrate,
        per_cycle=[spend(1, substrate), spend(1, donor), form(1, mature), form(1, spent)],
        publish_extent=True,
    )
    # Drazic et al. PMID 29581253, in vitro seeded beta/gamma barbed-end
    # elongation: acetylated ~2.2 times faster. Borrow only that ratio.
    # Reference is destinations.growth at its synthetic default 0.6/T.
    slow = parameter((0.6 / 2.2) / T, nonnegative=True)
    bypass = flow(source=substrate, target=polymer, rate=slow * substrate, publish_total=True)


enzyme = cell.stock(cytosol, "active_naa80", U)
donor = cell.stock(cytosol, "acetyl_coa", U)
coa = cell.stock(cytosol, "coa", U)
substrate = cell.stock(cytosol, "actb_processed_unacetylated", U)
processing = ActinAcetylation(
    enzyme=enzyme, donor=donor, spent=coa, substrate=substrate, mature=actb_protein, polymer=filament,
)
parts: tuple[Component, ...] = (
    processing,
    # Cytosolic coenzyme A is now also spent by the AASDHPPT transfer of
    # l06b_aasdhppt_fasn, R-HSA-199202, which takes the whole
    # 4'-phosphopantetheine arm onto the FAS ACP domain, alongside the
    # acyl transfer reactions that exchange this pool. A pool more than one
    # component spends needs one shared ceiling, declared with the stock.
    # No import of that module is added here.
    Access(pool=coa).named("cytosolic_coa_access"),
    synthesis(enzyme, 0.05 * U / T, source="Assume effective delivery sustaining 1 U NAA80."),
    degradation(enzyme, 0.05 / T, source="Borrow TTLL7 20 T lifetime for active transferase."),
)
# Illustrative enzyme and cofactor availability. No additional ACTB by default.
start: dict[Stock, Quantity] = {enzyme: 1 * U, donor: 1 * U, coa: 0 * U, substrate: 0 * U}
