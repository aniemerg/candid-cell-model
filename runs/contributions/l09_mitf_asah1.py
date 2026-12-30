"""R-HSA-9859104. MITF-M makes acid ceramidase, so the dimer limits it.

PMID 30254208 (Leclerc et al. 2019, abstract read, melanoma cells and
tumour sections): ASAH1 is identified as a new target of MITF, which puts
MITF in the control of sphingolipid metabolism, with low ASAH1 at the
invasive front. PMID 26553872 (abstract read) shows acid ceramidase
controls melanoma proliferation through sphingolipid metabolism, and PMID
31123060 is a review of MITF regulation; neither adds a rate. Reactome
lists the event among the MITF-M-dependent genes of lysosome biogenesis
and autophagy.

One MITF-M dimer occupies an ASAH1 element, the occupied element templates
a message from the shared polymerase completion share, and the shared
ribosomes translate it into the mature lysosomal pool of l10_asah1.
That translation replaces the earlier flat effective supply.

What limits the step and what the product does. The free MITF-M dimer:
every occupied element withholds one dimer from the PMEL enhancer, from
its own gene and from the HINT1 and LEF1 contacts, and K206 acetylation
and the HINT1 states take dimers out of reach altogether. The message also
competes for ribosomes with every other template. Downstream, more ASAH1
means more lysosomal ceramide turned into sphingosine and fatty acid, so
the SK1 route of l09_sphingosine sees more base, GalCer deacylation rises,
and the NAAA ceramidase of l09_naaa_ceramide loses substrate to it.

Assumed and not measured: the element itself as one lumped site, with no
sequence, number or position taken from the papers; direct binding rather
than an indirect effect, which the melanoma study does not separate; and
the maturation of the enzyme, since translation here delivers straight to
the mature pool, leaving
the signal peptide, transit and the autocatalytic split into alpha and
beta subunits lumped.

The dimer starts at zero. In its absence, the initial mature ASAH1 pool
declines through retirement. Compare mature ASAH1, lysosomal sphingosine
and PMEL output across a dimer pulse. Count one dimer per occupied element.
The earlier buffered-supply experiment can use l10_asah1.buffered_supply
in place of translation.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_mitf import PmelBinding, free as dimer
from runs.contributions.l10_asah1 import active as mature
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Asah1Element(PmelBinding):
    source = (
        "PMID 30254208 for the target, with no site and no constant. Borrow "
        "the PMEL enhancer values of l05_mitf unchanged, 1/(U T) capture and "
        "0.5/T release, and assume one dimer per element and one element for "
        "the gene. Chromatin gating is not applied here, as at the PMEL "
        "enhancer, so the site is always reachable."
    )


class Asah1Output(MNTTemplate):
    source = (
        "Direction only from PMID 30254208. Borrow the l04_mnt completion "
        "share per occupied element and its message decay. No transcription "
        "rate or fold is reported for this gene."
    )


vacant, bound = (cell.stock(nucleus, key, U) for key in ("asah1_mitf_element", "asah1_mitf_m"))
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "asah1_mrna", "asah1_inactive_mrna", "asah1_ribosomes"))
# 395 aa, about 45 kDa with its signal peptide (UniProt Q13510), on the
# 35.9 kDa at 1/T mass convention of l04_cebpa.
translation = tr.Translation(
    message=message, free=tr.free, engaged=engaged, product=mature, turnover=(35.9 / 45) / T,
).named("l09_asah1_translation")
parts: tuple[Component, ...] = (
    Asah1Element(factor=dimer, vacant=vacant, bound=bound).named("l09_asah1_mitf_binding"),
    Asah1Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                available=bound, message=message).named("l09_asah1_output"),
    tr.MessageDecay(message=message, inactive=inactive).named("l09_asah1_message_decay"),
    translation,
)
# The element is genomic and present; the factor is what is conditional.
start: dict[Stock, Quantity] = {vacant: 0.001 * U, bound: 0 * U, message: 0 * U,
                                inactive: 0 * U, engaged: 0 * U}
