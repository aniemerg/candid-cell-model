"""Q7L8J4 SH3BP5L reloads RAB11A-GDP left by the recycling GAP.

l05_aatk resets targeting RAB11A to GDP and nothing returned it.
PMID 30217979 (Jenkins 2018): the SH3BP5 coiled coil holds Rab11
in a GEF complex in the crystal, exchange is selective for Rab11,
and GEF-deficient SH3BP5 mutants lower active Rab11 in cells. The
abstract names SH3BP5. The paralog's activity rests on UniProt's
IDA exchange annotation for SH3BP5L on RAB11A from the same paper.

So occupancy here is more than contact. Binding displaces GDP and
holds one nucleotide-free RAB11A per GEF until GTP arrives. That
held pair is the physical interaction. The demonstrated change is
the exchange it completes. With little free GTP the GEF stays
occupied and reloading stalls.

RAB11A-GTP then serves the existing FIP3 carrier, ARHGAP1 docking,
WDR44 and FIP5 routes. Each reload takes one free GTP and returns
one free GDP. Total RAB11A adds the held nucleotide-free form.

Niu et al. (PMID 35579278) estimate 6.52e3 SH3BP5L copies per
primary human hepatocyte, so the GEF is present and scarce. Use a
catalytic 0.1 U against unit Rab pulses. That ratio is assumed. No
copies-to-U conversion, compartment split or active fraction is
claimed. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_asap1_fip3 import rab
from runs.contributions.l05_aatk import off
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_cyclase import gdp, gtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Rab11Reload(Component):
    source = (
        "Q7L8J4 GO:0005085 IDA PMID 30217979, RHEA:19669 exchange. "
        "In vitro kinetics are not converted to U/T. Borrow the two-stage "
        "form and 1/(U T) unit scales used for beta-PIX in l11_arhgef7. "
        "Assume GDP release on capture is not reversed and the held "
        "pair is protected from loss. Assume the cytosolic GEF reaches "
        "the membrane RAB11A pool the owners lump into cytosol. "
        "Hydrolysis stays with TBC1D9B in l05_aatk."
    )
    gef: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    loading = parameter(1 / (U * T), nonnegative=True)
    displace = cycle(rate=capture * gef * resting,
                     per_cycle=[move(1, resting, empty), spend(1, gef), form(1, released)])
    load = cycle(rate=loading * empty * donor,
                 per_cycle=[move(1, empty, active), spend(1, donor), form(1, gef)],
                 publish_extent=True)


free = cell.stock(cytosol, "free_sh3bp5l", U)
empty = cell.stock(cytosol, "sh3bp5l_nucleotide_free_rab11a", U)
reload = Rab11Reload(
    gef=free, resting=off, empty=empty, active=rab, donor=gtp, released=gdp,
).named("l08_sh3bp5l_rab11a_reload")
# No SH3BP5L translation is modeled. The effective supply absorbs
# transcription, translation and folding and balances loss at 0.1 U.
supply = synthesis(free, 0.01 * U / T, source="Assumed supply balancing loss at 0.1 U free GEF.")
loss = degradation(free, 0.1 / T, source="Assume 10 T free lifetime as for other free GEFs here.")
parts: tuple[Component, ...] = (
    reload,
    Access(pool=free).named("l08_sh3bp5l_access"),
    supply,
    loss,
)
start: dict[Stock, Quantity] = {free: 0.1 * U, empty: 0 * U}
