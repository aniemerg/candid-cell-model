"""The PITX2 promoter under an AP-2 dimer with the CITED2:p300 pair.

R-HSA-8864718: TFAP2A,TFAP2C homodimers with CITED2 bind the PITX2
gene promoter. Its references are PMIDs 22735262 and 15475956.

Measured, mouse, with occupancy. Bamforth 2004 (PMID 15475956, Nat
Genet) detected CITED2 and TFAP2 at the Pitx2c promoter in embryonic
hearts and found that they activate Pitx2c transcription in transient
transfection assays, while Cited2-null mice lacked Pitx2c expression
in the left lateral plate mesoderm along with laterality and
outflow-tract defects. That is promoter occupancy, transactivation and
loss of function, all for the same gene.

Measured, human mutations. Li 2012 (PMID 22735262, Biochem Biophys Res
Commun) found the CITED2 missense variants G184S and S192G, from
tetralogy of Fallot and aortic stenosis, reducing the cooperation
between CITED2 and TFAP2C in transactivating the human PITX2C gene,
and separately reducing CITED2's competition with HIF1-alpha for
CBP/p300. So the cooperation is human-validated by its loss, and the
coactivator CITED2 brings is p300, which is how l07_cited2_ap2 already
models it.

Two things the cell cannot express, stated not assumed. Both sources
concern the PITX2C isoform. This cell has one unspecified PITX2 pool,
in l04_pitx2, so feeding it here treats every PITX2 molecule as the
measured isoform and overstates the coverage; the isoform split is
unknown, not zero. And TFAP2C is not in the cell, as l07_tfap2a_cga,
l07_tfap2a_esr1 and l07_tfap2a_cgb3 all record; the AP-2alpha
homodimer of l07_tfap2a stands in for both family members, so the
TFAP2C-specific cooperation that Li 2012 measured is carried by an
AP-2alpha footprint.

Model, reusing the two files that already hold this chemistry. One
PITX2 element, taken by the AP-2alpha homodimer with the open-dependent
1/(U T) capture and 2 T residence of the TGFA site; the CITED2:EP300
pair of l07_cited2_ap2 then docks on that occupied element with its
1/(U T) capture and 2 T dwell, as it does at TGFA, ESR1 and CGA. Both
the bare and the docked state template at the l04_mnt completion
share, so the pair acts by holding the element and adding its own
occupied time rather than by a separate weight, which is all the
transactivation results support without a fold change. Allocate 0.001
U of the 1 U background locus weight, the figure the other single
promoters use; it absorbs the unmeasured Pol II share of this gene.

What another component sees. Each occupied element withdraws one
AP-2alpha homodimer from the TGFA element of l07_tfap2a_tgfa, the
CDH1-RB1 footprint of l07_tfap2a and the APOE element of l07_apoe_ap2,
and each docked element withdraws one CITED2:p300 pair from the TGFA,
ESR1 and CGA docks, and with it one p300 from the AUTS2 sites and the
TFF1 cycle in l07_auts2. The element draws its share of productive Pol
II against the ACTB and ALDH2 background, and the new message draws the
shared ribosome pool.

One owner for a factor that had none. l04_pitx2 declared unmodified
PITX2 at zero with neither a source nor a loss, so the cyclin D1
protection it drives could only run on a hand-set amount. This file
owns both now: translation stands for synthesis and the module's own
assumption of prompt availability, and the loss borrows the 10 T free
transcription-factor lifetime this cell uses for MNT, FOXA2 and KLF4.
The sharing policy the second draw needs was added in l04_pitx2, the
owner of the stock, and nothing else there changed.

Then the output reaches cell-cycle control. PITX2 with HuR captures the
CCND1 message, and the captured message carries a separate protected
translation into cyclin D1, so more PITX2 moves CCND1 message from the
shared, HuR-competed pool into the protected one and raises cyclin D1
output. That is the process this element feeds, and it is now driven by
AP-2alpha and CITED2 supply instead of by a number.

Conditional on the contexts its inputs carry: AP-2alpha supply and the
CITED2 pulse are both optional in their owners, and free p300 is held
near 1 U by l07_auts2, so nothing is transcribed here in the generic
baseline. Compare matched AP-2alpha supply with and without the CITED2
pulse, and follow the message, PITX2, the protected CCND1 message and
cyclin D1, and the dimer, pair and p300 the other elements lose.
Implemented and parsed only, not run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l04_pitx2 as factor, l07_cited2_ap2 as cit, l07_tfap2a as ap2
from runs.contributions import transcription as tx, translation as tr
from runs.contributions.l07_tfap2a_tgfa import Ap2Site, TgfaOutput
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class Pitx2Ap2Site(Ap2Site):
    source = (
        "PMID 15475956 detected TFAP2 at this promoter. Keep the "
        "bare-dimer open-dependent 1/(U T) capture and 2 T residence of "
        "the TGFA site, so the promoters differ only in their weight."
    )


class Pitx2CitedDock(cit.CitedTwoContact):
    source = (
        "PMIDs 15475956 and 22735262: CITED2 is at this promoter and "
        "cooperates with an AP-2 family dimer to transactivate it. Keep "
        "the l07_cited2_ap2 capture of 1/(U T) and 2 T dwell for one "
        "CITED2:p300 pair per occupied element. No measured affinity."
    )


class Pitx2Output(TgfaOutput):
    source = (
        "PMIDs 15475956 and 22735262, direction only. The l04_mnt "
        "completion share per occupied element, equal for the bare and "
        "the pair-docked state, with rapid processing and export. No "
        "fold change is reported, so the pair adds occupied time only."
    )


vacant, bare, with_cited = (cell.stock(nucleus, key, U) for key in (
    "pitx2_ap2_vacant", "pitx2_tfap2a_dimer", "pitx2_tfap2a_cited2_ep300",
))
message, inactive, engaged = (cell.stock(cytosol, key, U) for key in (
    "pitx2_mrna", "pitx2_inactive_mrna", "pitx2_ribosomes",
))
# The AP-2alpha-occupied state is drawn by dimer release and by the
# CITED2 dock, so its policy sits here. The vacant element, the docked
# state and the message are each drawn by one component. The dimer keeps
# its policy in l07_tfap2a, the CITED2:p300 pair in l07_cited2_ap2, p300
# in l07_auts2, and unmodified PITX2 in l04_pitx2.
parts: tuple[Component, ...] = (
    Pitx2Ap2Site(free=ap2.dimer, vacant=vacant, bound=bare, opened=ac.opened,
                 closed=ac.closed).named("l07_pitx2_ap2_binding"),
    Access(pool=bare).named("l07_pitx2_ap2_bound_access"),
    Pitx2CitedDock(reader=cit.pair, free=bare, bound=with_cited).named("l07_pitx2_cited2_dock"),
    *(Pitx2Output(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                  available=state, message=message).named(f"l07_pitx2_{label}_output")
      for state, label in ((bare, "ap2"), (with_cited, "cited2_ap2"))),
    tr.MessageDecay(message=message, inactive=inactive).named("l07_pitx2_message_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged,
                   product=factor.free).named("l07_translate_pitx2"),
    pt.degradation(factor.free, 0.1 / T,
                   source="Borrow the 10 T free transcription factor lifetime used for MNT, "
                          "FOXA2 and KLF4. PITX2 held on the CCND1 message is protected."),
)
# 0.001 U of the 1 U background locus weight, as at the other single
# promoters. Element vacant, no message and no factor yet.
start: dict[Stock, Quantity] = {
    vacant: 0.001 * U,
    **{s: 0 * U for s in (bare, with_cited, message, inactive, engaged)},
}
