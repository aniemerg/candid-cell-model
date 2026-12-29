"""Add REV-ERBα repression and a PPARA input to NPAS2 expression.

R-HSA-1368065. The RORA and p300 route at the Npas2 RORE is already
in l07_npas2 (R-HSA-5663246). PMID 24196956 (mammalian Npas2 promoter
studies, PMC3868767) reports nuclear receptor control of Npas2 with
RORalpha activating and REV-ERBalpha repressing through the same
elements. Reuse the l07_nr1d1 productive repressor form: two
heme-loaded receptors and one NCOR1 take one vacant RORE, which RORA
then cannot engage. The paired stoichiometry is borrowed from the
Bmal1 promoter and assumed here.

The event title also names PPARA as a positive regulator. Its
references do not show a PPARA element in this gene, so that
direction rests on the Reactome event. Add one PPARA element with
free NCOA1, assumed independent of the RORE, feeding the existing
NPAS2 message. PMID 9012850 is the NPAS2 cloning report.

What limits this step is the vacant RORE shared by the RORA set and
the heme-loaded repressor, with heme and NCOR1 setting the repressor
side. Less message leaves less NPAS2 to pair with BMAL1, so more
free BMAL1 remains for CLOCK. Compare heme at fixed RORA, and a PPARA
pulse at fixed heme. Count a blocked RORE once for the promoter and
NCOR1 and twice for heme and receptor. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions import l07_npas2 as target, l07_nr1d1 as rev
from runs.contributions.l04_apoa5_ppara import ppara_message
from runs.contributions.l07_ncoa1 import free as ncoa1
from runs.contributions.l10_ppara import ncor
from runs.nuclear_inventory import cell, nucleus


class Npas2Silencing(rev.RevSilencing):
    source = (
        "PMID 24196956. Borrow the Bmal1 paired occupancy with NCOR1, "
        "1 T at unit inputs and 2 T residence."
    )


blocked = cell.stock(nucleus, "npas2_two_holo_nr1d1_ncor1", U)
parts: tuple[Component, ...]
start: dict[Stock, Quantity]
parts, start, message = ppara_message("npas2", ncoa1, message=target.message)
parts += (
    Npas2Silencing(holo=rev.loaded, corepressor=ncor, promoter=target.site,
                   blocked=blocked).named("l04_npas2_nr1d1_silencing"),
)
start[blocked] = 0 * U
