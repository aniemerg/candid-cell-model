"""R-HSA-6787447, PMID 21890497. Human Gln tRNA is a TRMU
substrate, yet depletion need not arrest translation. For a finite
taurinomethylated cohort allow EARS2 charging before or after
thiolation. Stop at glutamyl-tRNA(Gln), prior to transamidation.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs.contributions import l03_ears2 as e, l03_trmu as sulfur, l03_rars2 as arg
from runs.contributions.l10_exchange import atp_m
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell


class GlnSulfur(Component):
    source = (
        "RHEA:47040. Borrow Glu thiolation efficiency and donor-pair "
        "accounting. Use EARS2's Gln coefficient (PMC2752530 Table S3) "
        "unchanged without sulfur as a null assumption. Apply the same "
        "2/T caps as the Glu route."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    glutamate: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    amp: Stock = reads_amount(U)
    ppi: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    donors = share(donor, capacity=limit * donor, grant=proportional)
    fates = share(substrate, capacity=limit * substrate, grant=proportional)
    modify = cycle(
        rate=sulfur.thiolation.activity * enzyme * substrate * atp * donor,
        per_cycle=[spend(1, substrate), spend(1, atp), spend(1, donor),
                   form(1, modified), form(1, spent), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )
    charge = cycle(
        rate=e.charging.activity * ligase * glutamate * atp * substrate * 0.5,
        per_cycle=[spend(1, substrate), spend(1, atp), spend(1, glutamate),
                   form(1, loaded), form(1, amp), form(1, ppi)],
        publish_extent=True,
    )


substrate = cell.stock(matrix, "unthiolated_trna_gln", U)
loaded = cell.stock(matrix, "unthiolated_glu_trna_gln", U)
route = GlnSulfur(enzyme=sulfur.active, substrate=substrate, modified=e.gln,
                  donor=sulfur.donor, spent=sulfur.spent, ligase=e.active,
                  glutamate=e.glutamate, loaded=loaded, atp=atp_m, amp=arg.amp, ppi=arg.ppi)
parts: tuple[Component, ...] = (route,)
# Move part of e.gln to substrate at fixed total Gln RNA. With a
# concurrent Glu pulse, each sulfur transfer uses one donor pair.
# Include loaded alongside e.intermediate when counting glutamate use.
start: dict[Stock, Quantity] = {substrate: 0 * U, loaded: 0 * U}
