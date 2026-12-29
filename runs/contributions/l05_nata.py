"""Cotranslational acetyl transfer to a cohort of NatA-eligible chains.

R03 CPX-6271 Description, GO:0004596 (complex evidence ECO:0000353).
Assume a persistent message cohort whose chains become eligible immediately
after initiation. Methionine removal and ribosome docking are implicit.
No template specificity is assigned to the existing ACTB or ALDH2 cohorts.

Gottlieb & Marmorstein, PMCID PMC6031454, recombinant human NatA kinetics
with H4 peptide and acetyl-CoA (micromolar concentrations, turnover in
1/s). Borrow the ordered donor-first mechanism only. Assume rapid donor
equilibration and negligible sequestration between transfers. Saturate
donor occupancy at a synthetic half-point of half the initial pool.
Use linear chain dependence in the low-client approximation. No HYPK
regulation. U and T are arbitrary. Rates assume transfer and
completion compete over similar times at unit substrate abundance.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount,
    share, spend,
)
from runs import protein_turnover as pt
from runs.contributions import translation as tr
from runs.contributions.l01_naa80 import coa, donor as acetyl_coa
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NatA(Component):
    source = (
        "CPX-6271 Description and RHEA:50496. Track one acetyl donor per "
        "N-terminus. Release CoA and reuse the NAA10-NAA15 complex. "
        "Approximate turnover on the entire active enzyme pool."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    coa: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    half = parameter(0.5 * U, within=(0.001, 1000))
    activity = parameter(2 / (U * T), nonnegative=True)
    # Synthetic proportional limits for competition with NAA80 and completion.
    # Five unit demands on cytosolic acetyl-CoA now, counting the
    # ACAT2 condensation of l05_acat2, which spends two per turn.
    ceiling = parameter(5 / T, nonnegative=True)
    donor_access = share(donor, capacity=ceiling * donor, grant=proportional)
    chain_access = share(engaged, capacity=ceiling * engaged, grant=proportional)
    transfer = cycle(
        rate=activity * enzyme * donor / (donor + half) * engaged,
        per_cycle=[
            spend(1, donor), spend(1, engaged), form(1, coa), form(1, modified),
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
    enzyme=active, donor=acetyl_coa, coa=coa, engaged=engaged, modified=modified,
)
completion = ModifiedCompletion(modified=modified, free=tr.free, product=acetylated)
parts: tuple[Component, ...] = (synthesis, loss, client, nata, completion)
# Initially no tracked clients. The finite donor cohort
# is cytosolic only, independent of the implicit nuclear histone donor.
start: dict[Stock, Quantity] = {
    active: 0.25 * U,
    message: 0 * U, engaged: 0 * U, modified: 0 * U, plain: 0 * U, acetylated: 0 * U,
}
