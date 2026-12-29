"""Close the CLOCK-dependent supply loop at the existing SIRT1 promoter.

R-HSA-9958954, 10.1002/hep.26992. Borrow positive transcription
and E-box occupancy from mouse hepatocytes. Treat the two E-boxes as
one responsive unit. Select only l07_clockac.modified as productive,
taking CLOCK phosphorylation as implicit and acetyl-BMAL1 as a proxy
for the active interval before CRY binding. Exact modification
requirements are unresolved. No extra DNA, acetylation or Pol II.

At equal CLOCK and donor supply, allocate 0.001 U competent promoter
from background and compare low and high CRY. Follow inducible message,
free SIRT1, NAD use and K538 reset. Promoter remains occupied across
completions. Count each exported message until inactivation. Effective
translation, folding and nuclear import stay in the existing supply,
including basal expression. No second translation flux.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, reads_amount, reads_flow
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_clockac as locus, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SirtTranscript(MNTTemplate):
    source = "R-HSA-9958954. Borrow MNT productive weight and rapid export per open active site."


class SirtSupply(Component):
    source = (
        "10.1002/hep.26992 motivates direction only. Borrow l07_chd6 "
        "twofold limit and 0.001 U midpoint for effective supply."
    )
    supply: Flow = reads_flow(U / T)
    message: Stock = reads_amount(U)
    induce = control(target=supply, replace=supply.baseline * (1 + message / (0.001 * U + message)))


message = cell.stock(cytosol, "sirt1_inducible_mrna", U)
inactive = cell.stock(cytosol, "sirt1_inactive_mrna", U)
start: dict[Stock, Quantity] = {message: 0 * U, inactive: 0 * U}
supply, = (p for p in locus.parts if isinstance(p, pt.Synthesis) and p.protein.key == locus.s.sirt1.key)
parts: tuple[Component, ...] = (
    SirtTranscript(productive=ac.productive, actb=tx.actb_available,
                   aldh2=tx.aldh2_available, available=locus.modified, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("sirt1_induced_decay"),
    SirtSupply(supply=supply.produce, message=message),
)
