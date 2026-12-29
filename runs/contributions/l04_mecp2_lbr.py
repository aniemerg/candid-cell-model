"""MeCP2 binds the lamin B receptor at the inner nuclear membrane.

Reactome R-HSA-9018594 (release 99): MECP2 + LBR -> MECP2:LBR.
Guarda et al. 2009 (Exp Cell Res 315:1895, PMID 19331822): MeCP2
binds the nucleoplasmic N-terminal region of LBR in binding assays,
a proposed link between methylated heterochromatin and the envelope.
No affinity, stoichiometry beyond 1:1 or in-cell rate is taken.

Model. Free nuclear MeCP2 (l07_mecp2, translated in l06_mir132) and
the optional inner-membrane LBR cohort (l06_lbr) form one reversible
pair. LBR's sterol C14 reductase is its C-terminal membrane domain,
so the paired form keeps the same reduction of the shared triene
with NADPH. Without that second route, pairing would wrongly lower
sterol flux.

What limits. LBR is the default limiting partner: its cohort starts
at zero against 1 U MeCP2, and MeCP2 is very abundant in neurons
(about 1.6e7 per nucleus, Skene et al. 2010, Mol Cell 37:457, mouse
brain). With LBR supplied, free MeCP2 falls and the two existing
competitors see it: capture at the methylated BDNF promoter, which
then templates more BDNF message, and capture at other maintained
CpGs. Sum free + BDNF-bound + CpG-bound + LBR-bound for MeCP2 and
free + paired for LBR.

Assumed. Envelope and DNA binding are exclusive here, an upper bound
on competition, since a bridging MeCP2 could hold both. Rates match
the l07_mecp2 site capture. Paired LBR is exempt from the free-form
loss. Hepatocyte MeCP2 half-lives of 120 and 136 h (Mathieson et al.
2018, PMID 29449567, Data 2 row 2605) support leaving MeCP2 loss out
of a short pulse. Hours are not mapped to T. No tested behavior is
claimed.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l02_tm7sf2 import diene, nadp, nadph, triene
from runs.contributions.l04_tead1 import TeadOccupancy
from runs.contributions.l06_lbr import EnvelopeReduction, active
from runs.contributions.l07_mecp2 import mecp2
from runs.nuclear_inventory import cell, nucleus


class EnvelopeCapture(TeadOccupancy):
    source = (
        "R-HSA-9018594, PMID 19331822. One MeCP2 per LBR. Borrow the "
        "l07_mecp2 values, 1 T capture at unit inputs and 2 T residence, "
        "so envelope and methylated sites compete on equal terms."
    )


class PairedReduction(EnvelopeReduction):
    source = (
        "Q14739 RHEA:18563. Assume MeCP2 on the N-terminal region leaves "
        "the membrane reductase domain unchanged. Same 1/(U² T) scale "
        "as free LBR in l06_lbr. The enzyme is retained."
    )


paired = cell.stock(nucleus, "inner_membrane_lbr_mecp2", U)
# MeCP2 and LBR keep their one sharing policy each, in l07_mecp2 and
# l06_lbr. Only release draws the pair.
parts: tuple[Component, ...] = (
    EnvelopeCapture(factor=mecp2, site=active, occupied=paired).named("l04_mecp2_lbr_capture"),
    PairedReduction(enzyme=paired, substrate=triene, product=diene, donor=nadph,
                    spent=nadp).named("l04_lbr_mecp2_reduction"),
)
start: dict[Stock, Quantity] = {paired: 0 * U}
