"""R-HSA-9931531. Alternative productive states of the NR1D1 template.

PMID 12377782, human promoter data support RORA. PMC3458568 supports
a peripheral mouse RORγ1 response. Borrow matched PPARGC1A and NRIP1
cohort from CLOCK and require one EP300. NRIP1 is a passenger assumption.
One productive footprint at a time limits Pol II weight, without
inferring steric exclusion between individual E-box and ROR motifs.

Increasing matched ROR sets can hold promoter away from CLOCK while
competing for p300 with ARNTL. Only fully recruited footprints contribute
to the existing NR1D1 transcript, heme binding and ELOVL3 repression.
Count each state once toward promoter and receptor-set balances.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions import l07_arntl as bm, l07_nr1d1 as rev, transcription as tx
from runs.contributions.l07_auts2 import p300
from runs.contributions.l07_clock_rai1 import sets
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_rorb import RorPartner
from runs.nuclear_inventory import cell, nucleus


start: dict[Stock, Quantity] = {}
parts: tuple[Component, ...] = (RemodelerAccess(pool=rev.site).named("nr1d1_promoter_access"),)
for label, cohort in (("nr1d1_rora", bm.partners), ("nr1d1_rorc", sets)):
    bound = cell.stock(nucleus, label + "_cohort", U)
    active = cell.stock(nucleus, label + "_p300", U)
    start.update({bound: 0 * U, active: 0 * U})
    parts += (
        bm.ROREBinding(free=cohort, vacant=rev.site, bound=bound, opened=ac.opened,
                       closed=ac.closed).named(label + "_dock"),
        RemodelerAccess(pool=bound).named(label + "_access"),
        RorPartner(scaffold=bound, partner=p300, assembled=active).named(label + "_recruit"),
        rev.Nr1d1Message(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                         available=active, message=rev.message).named(label + "_express"),
    )
