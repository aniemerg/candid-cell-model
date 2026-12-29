"""Add the MAG gene to the myelinating Schwann cell cohort, on the same
SOX10-then-EGR2 element geometry and through the same ER machinery as MPZ.

Reactome R-HSA-9614778 "MAG gene expression" (human release 99,
BlackBoxEvent, in R-HSA-9619665 EGR2 and SOX10-mediated initiation of
Schwann cell myelination), with EGR2, SOX10 and ADGRV1 listed as its
regulators.

Measured context. PMID 16923174 (Jang and Svaren, J Neurochem 2006)
detects EGR2 bound to myelin target genes in vivo during peripheral nerve
myelination, which is the occupancy this arm represents. PMID 11394999
(Nagarajan et al., Neuron 2001) shows EGR2 mutations from inherited
neuropathies inhibiting myelin gene expression dominant-negatively, so
the direction is EGR2-dependent activation. PMID 18634568 (Jones et al.,
Neuron Glia Biol 2007) is the source for SOX10 and EGR2 acting together
on myelin genes and is already the basis of the composite element in
l01_mpz. PMID 27859941 (Mehta and Piao, Dev Dyn 2017), the adhesion GPCR
review behind the ADGRV1 annotation, is context only: no ADGRV1 stock
exists here and that input is unknown, not zero. None of them reports an
occupancy or a rate, so every constant is borrowed from the MPZ arm.

What this reuses, deliberately. l01_mpz already built this geometry for
myelin protein zero: SOX10 takes an accessible site, EGR2 then joins it
on a composite element, the dual-occupied state takes the l04_mnt Pol II
completion share, and the message is translated at SEC61 and cleaved by
signal peptidase. MAG is also a type I membrane glycoprotein with a
cleaved signal peptide, so this file takes the same classes and the same
machinery rather than new ones, and adds only the second gene. Everything
MAG needs is therefore shared: free SOX10 with the MPZ site and with the
MITF-PAX3 arm of l05_sox10, nuclear EGR2 with the MPZ element and the
NAB2 feedback of l07_egr2_nab2, SEC61 channels and ribosomes with every
other secretory cargo, and the signal peptidase of l06_cdh1_spc with the
cadherin and MPZ chains. Supplying MAG therefore slows MPZ maturation at
fixed factor and channel supply, which is the point of adding it here
instead of in isolation.

What is left out. MAG's own job, binding axonal gangliosides and NgR, has
no partner in this cell, so this stops at the cleaved ER chain, as the
MPZ arm stops before Golgi maturation. The two MAG isoforms from
alternative splicing are not separated, the glycosylation the name refers
to is not represented, and no loss is given to the cleaved chain, which
keeps the MPZ arm's convention that ER product pools accumulate within a
pulse. ADGRV1 and any contribution of the intragenic elements Jang and
Svaren map are unknown here, not zero.

Conditional on the myelinating state. The site cohort starts at zero like
the MPZ one, and SOX10 and EGR2 both start empty in their owners, so in a
cell that is not a myelinating Schwann cell nothing here runs. Supply
0.001 U of site and compare mag_mrna, mpz_mrna, free SEC61 channels and
the cleaved chains across an EGR2 pulse at fixed SOX10. Illustrative, not
a prediction. Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l01_mpz import MpzEnhancer, MpzSite
from runs.contributions.l04_hoxb3 import egr2
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l05_sox10 import free
from runs.contributions.l06_cdh1_spc import CadherinSignalRemoval, active
from runs.contributions.l06_secretory import LuminalTransit, site
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class MagSite(MpzSite):
    source = (
        "PMID 16923174 and PMID 18634568. Same SOX10 contact as the MPZ "
        "site: borrowed 1/(U T) accessible capture and 2 T residence, no "
        "measured difference between the two genes to justify another."
    )


class MagEnhancer(MpzEnhancer):
    source = (
        "PMID 11394999 for EGR2-dependent myelin gene expression and PMID "
        "18634568 for SOX10 with EGR2. Same composite element order, SOX10 "
        "first then EGR2, and the same borrowed rates as the MPZ enhancer."
    )


class MagOutput(MNTTemplate):
    source = "PMID 16923174, direction only. One MAG RNA per allocated completion, as for MPZ."


class MagEntry(LuminalTransit):
    source = (
        "MAG is a type I membrane glycoprotein with a cleaved signal "
        "peptide, so borrow the SEC61 insertion of the MPZ chain unchanged. "
        "Topology beyond entry is not resolved."
    )


class MagCleavage(CadherinSignalRemoval):
    source = "Borrow the signal peptidase step used for the MPZ and cadherin chains."


vacant, bound, dual = (cell.stock(nucleus, key, U) for key in
                       ("mag_site", "mag_sox10", "mag_sox10_egr2"))
message, inactive, busy, new, product, signal = (cell.stock(cytosol, "mag_" + key, U)
                                                 for key in ("mrna", "inactive_mrna", "sec61_80s",
                                                             "er_new", "er_cleaved", "er_signal"))
# Free SOX10 keeps its policy in l05_sox10 and nuclear EGR2 its one policy
# in l01_mpz; SEC61 channels, ribosomes and the peptidase keep theirs with
# their owners. The SOX10-occupied site here is drawn by its own release
# and by EGR2 joining, so its policy is published here with it.
parts: tuple[Component, ...] = (
    MagSite(free=free, vacant=vacant, bound=bound, opened=ac.opened,
            closed=ac.closed).named("l04b_mag_sox10_site"),
    MagEnhancer(first=bound, second=egr2, pair=dual).named("l04b_mag_sox10_egr2_element"),
    Access(pool=bound).named("l04b_mag_sox10_access"),
    MagOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
              available=dual, message=message).named("l04b_mag_tx"),
    tr.MessageDecay(message=message, inactive=inactive).named("l04b_mag_decay"),
    MagEntry(template=message, channel=site, ribosome=tr.free, complex_=busy,
             lumen=new).named("l04b_mag_entry"),
    MagCleavage(enzyme=active, chain=new, product=product, signal=signal).named("l04b_mag_cleavage"),
)
start: dict[Stock, Quantity] = {
    s: 0 * U for s in (vacant, bound, dual, message, inactive, busy, new, product, signal)
}
