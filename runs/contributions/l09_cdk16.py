"""Q00536, PMID 16461345. PCTAIRE1 phosphorylates NSF and reduced
kinase activity enhances NSF association in COS-7 cells. Apply to
the cytosolic recycling cohort, using CCNY-bound CDK16 as the active
kinase. The cyclin identity in this particular reaction is assumed.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l04_ccny import bound
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_cog import nsf
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class NSFAssemblyPause(Component):
    source = (
        "Assume rapid subunit exchange in free NSF. Count six subunits "
        "as one set, with one regulatory phosphorylation sufficient "
        "to prevent reassembly of that set. Use the l04_ccny 1 T "
        "unit-input scale. Assume excess phosphatase and a 2 T mean "
        "delay to dephosphorylation and reassembly."
    )
    kinase: Stock = reads_amount(U)
    hexamer: Stock = reads_amount(U)
    paused: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    recovery = parameter(0.5 / T, nonnegative=True)
    pause = cycle(rate=transfer * kinase * hexamer * atp,
                  per_cycle=[move(1, hexamer, paused), move(1, atp, adp)])
    resume = cycle(rate=recovery * paused,
                   per_cycle=[move(1, paused, hexamer), form(1, pi)])


paused = cell.stock(cytosol, "phosphorylated_nsf_subunit_sets", U)
# l11_tgn_snap owns free hexamer supply, access and loss. Include
# paused sets in the total along with particle-bound hexamers.
parts: tuple[Component, ...] = (
    NSFAssemblyPause(kinase=bound, hexamer=nsf, paused=paused, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {paused: 0 * U}
