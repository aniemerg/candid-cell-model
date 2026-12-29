"""Cotranslational acetyl transfer to a cohort of NatA-eligible chains.

R03 CPX-6271 Description, GO:0004596 (complex evidence ECO:0000353).
Assume a persistent message cohort whose chains become eligible immediately
after initiation. Methionine removal and ribosome docking are implicit.
No template specificity is assigned to the existing ACTB or ALDH2 cohorts.

Gottlieb & Marmorstein, PMCID PMC6031454, recombinant human NatA kinetics
with H4 peptide and acetyl-CoA (micromolar concentrations, turnover in
1/s). Borrow the ordered donor-first mechanism only. Model reversible
donor loading explicitly and pool peptide encounter and transfer. No HYPK
regulation. U and T are arbitrary. Rates assume loading, transfer and
completion compete over similar times at unit substrate abundance.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs import protein_turnover as pt
from runs.contributions import translation as tr
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NatA(Component):
    source = (
        "CPX-6271 Description and RHEA:50496. Track one acetyl donor per "
        "N-terminus. Release CoA and reuse the NAA10-NAA15 complex. "
        "Assume only free enzyme turns over during this cohort."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    binding = parameter(2 / (U * T), nonnegative=True)
    dissociation = parameter(0.5 / T, nonnegative=True)
    activity = parameter(2 / (U * T), nonnegative=True)
    # Proportional limits for competing binding/loss, unloading/transfer,
    # and completion/transfer. These high synthetic caps allow equal access.
    ceiling = parameter(4 / T, nonnegative=True)
    enzyme_access = share(enzyme, capacity=ceiling * enzyme, grant=proportional)
    loaded_access = share(loaded, capacity=ceiling * loaded, grant=proportional)
    chain_access = share(engaged, capacity=ceiling * engaged, grant=proportional)
    bind = cycle(
        rate=binding * enzyme * donor,
        per_cycle=[spend(1, enzyme), spend(1, donor), form(1, loaded)],
    )
    unload = cycle(
        rate=dissociation * loaded,
        per_cycle=[spend(1, loaded), form(1, enzyme), form(1, donor)],
    )
    transfer = cycle(
        rate=activity * loaded * engaged,
        per_cycle=[
            spend(1, loaded), spend(1, engaged), form(1, enzyme), form(1, coa), form(1, modified),
        ],
        publish_extent=True,
    )


class ModifiedCompletion(Component):
    source = "Assume acetylated chains finish with the same default rate as other translations."
    modified: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    finish = cycle(
        rate=turnover * modified,
        per_cycle=[spend(1, modified), form(1, free), form(1, product)],
    )


active = cell.stock(cytosol, "active_nata", U)
loaded = cell.stock(cytosol, "nata_acetyl_coa", U)
acetyl_coa = cell.stock(cytosol, "acetyl_coa", U)
coa = cell.stock(cytosol, "coa", U)
message = cell.stock(cytosol, "nata_client_mrna", U)
engaged = cell.stock(cytosol, "nata_client_ribosomes", U)
modified = cell.stock(cytosol, "ribosomes_with_nata_acetylated_client", U)
plain = cell.stock(cytosol, "nata_unmodified_clients", U)
acetylated = cell.stock(cytosol, "nata_acetylated_clients", U)

synthesis = pt.synthesis(active, 0.025 * U / T, source="Assume 0.025 U/T assembled NatA supply.")
loss = pt.degradation(active, 0.1 / T, source="Synthetic loss balancing supply at 0.25 U free.")
client = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=plain,
).named("translate_nata_clients")
nata = NatA(
    enzyme=active, donor=acetyl_coa, loaded=loaded, coa=coa, engaged=engaged, modified=modified,
)
completion = ModifiedCompletion(modified=modified, free=tr.free, product=acetylated)
parts: tuple[Component, ...] = (synthesis, loss, client, nata, completion)
# Initially no tracked clients or loaded complexes. The finite donor cohort
# is cytosolic only, independent of the implicit nuclear histone donor.
start: dict[Stock, Quantity] = {
    active: 0.25 * U, loaded: 0 * U, acetyl_coa: 0.5 * U, coa: 0 * U,
    message: 0 * U, engaged: 0 * U, modified: 0 * U, plain: 0 * U, acetylated: 0 * U,
}
