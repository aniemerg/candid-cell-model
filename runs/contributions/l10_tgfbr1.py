"""A closed SMAD2 pulse competing with SMAD1 for SMAD4.

P36897 GO:0004675 and GO:0046332. PMID 9346966 cell and peptide assays
support recognition after phosphorylation of Ser465 and Ser467. Represent
two successive single-phosphate transfers without specifying order.
PMID 11274206 purified recombinant SMAD2 and SMAD4 formed stable dimers.
Choose this minimal binding state, omitting larger assemblies and nuclear
transfer. Measure competition via l07_smad.heterotrimer and bound CBP.
No downstream transcription or phosphatase step in this short pulse.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend,
)
from runs.contributions.l07_smad import smad4
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SmadActivation(Component):
    source = (
        "Assume one T per transfer at unit active receptor and ATP. "
        "Borrow 2 T residence and 2/T access from l07_smad. "
        "ATP spent equals mono + twice the doubly modified cohort including dimers."
    )
    receptor: Stock = reads_amount(U)
    unmodified: Stock = reads_amount(U)
    mono: Stock = reads_amount(U)
    dual: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(partner, capacity=ceiling * partner, grant=proportional)
    first = cycle(
        rate=activity * receptor * unmodified * atp,
        per_cycle=[spend(1, unmodified), spend(1, atp), form(1, mono), form(1, adp)],
        publish_extent=True,
    )
    second = cycle(
        rate=activity * receptor * mono * atp,
        per_cycle=[spend(1, mono), spend(1, atp), form(1, dual), form(1, adp)],
        publish_extent=True,
    )
    pair = cycle(rate=association * dual * partner,
                 per_cycle=[spend(1, dual), spend(1, partner), form(1, bound)])
    separate = cycle(rate=release * bound,
                     per_cycle=[spend(1, bound), form(1, dual), form(1, partner)])


active, smad2, mono, dual, bound = (
    cell.stock(cytosol, name, U)
    for name in ("active_tgfbr1", "smad2", "smad2_mono_p", "smad2_dual_p", "smad2_smad4")
)
path = SmadActivation(receptor=active, unmodified=smad2, mono=mono, dual=dual,
                      partner=smad4, bound=bound, atp=atp_c, adp=adp_c)
parts: tuple[Component, ...] = (
    path,
    synthesis(active, 0 * U / T, source="No sustained input during a defined active receptor pulse."),
    degradation(active, 0.25 / T, source="Assume 4 T mean active surface lifetime."),
)
# Start without receptor signal and with 1 U available substrate.
start: dict[Stock, Quantity] = {active: 0 * U, smad2: 1 * U, mono: 0 * U, dual: 0 * U, bound: 0 * U}
