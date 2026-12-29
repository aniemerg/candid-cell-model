"""R-HSA-429749. SLC5A8 brings nicotinate, lactate and butyrate in too.

The record's cargo is a set, monocarboxylates transported by SLC5A8,
with two Na+ per carboxylate, and it sits in nicotinate metabolism
because Covarrubias et al. 2021 (PMID 33353981, review) name SLC5A8 as
one of the transporters that feeds extracellular nicotinate into the
Preiss-Handler route. l11_smct1 already builds the transporter and one
cargo, pyruvate, and owns the surface SLC5A8 stock, its maturation and
its loss. This file adds three more members of the same set on that
same transporter, without touching that file.

Evidence by kind. Measured: PMID 15090606 (Coady et al. 2004, J Physiol)
expressed the human protein in Xenopus oocytes and found electrogenic
Na+-coupled transport of small monocarboxylates, two Na+ per
carboxylate; PMID 14966140 (Miyauchi et al. 2004, JBC) identified human
SLC5A8 as a Na+-coupled transporter for short-chain fatty acids, which
is the support for butyrate here. Those two references also give the
2:1 stoichiometry that l11_smct1 had to borrow from a ketone-transport
paper, so the number it assumed is now directly supported for the human
protein. Borrowed: every rate. The symport class of l11_smct1 is
instantiated unchanged, so each cargo inherits its 0.05/(U U U T)
coefficient, scaled there to 0.45/T at 3 U outside sodium and unit
surface protein, and the same low-occupancy linear form. Assumed: that
the four cargoes move on equal scales, and that they do not compete for
the transporter. Each cargo reads the same surface stock and is first
order in its own bath pool, which is defensible only in the low
occupancy regime l11_smct1 was written for; above it one site should
carry a shared saturable denominator over all four. Unknown, not zero:
no Km, selectivity order or turnover number for human SLC5A8 is used.
The nicotinate assignment itself rests on a review, not on a transport
assay cited here, so it is the weakest of the three.

What changes and who sees it. Each bath pool falls while its cytosolic
partner rises, and two sodium move inward with every carboxylate, so
external sodium falls and cytosolic sodium rises. The Na+/K+-ATPase in
l10_nak answers that at ATP cost, and the pyruvate cargo of l11_smct1,
the LPC uptake of l12_mfsd2a and the MFSD2A route all draw the same
gradient, so loading one cargo slows the others through sodium alone.

What uses the delivered cargo. Nicotinate is the one the record is
filed under, and the cytosolic nicotinate pool of l10_naprt had no
supply at all before this: NAPRT takes it with PRPP and one ATP to
nicotinic acid mononucleotide, NMNAT1 in l10_nmnat1 makes deamido-NAD
from that, and NADSYN1 in l06_nadsyn1 amidates it with glutamine to
NAD+, the shared pool that LDH in l06_ldh4, ADH5 in l06_hete20 and
15-PGDH in l03_hpgd all read. So an external nicotinate pulse reaches
cellular NAD+ through four owned steps, and it competes with QPRT for
PRPP on the way. Lactate arrives in the cytosolic pool that LDH
oxidizes, and it comes from the same bath pool that proton-coupled MCT1
draws in l10_mct1 and l08_mct1_pair, so the sodium-coupled and
proton-coupled routes now compete for one external pool; that pool had
two drains and no allocation policy, so one is added at its
declaration. Butyrate arrives in the cytosolic pool of l08_mct1_pair,
which already moves it to the matrix for the ACSM ligases.

Not included. The drugs and other carboxylates in the record's cargo
set, any voltage term for the electrogenic step, and the colonic
context in which SLC5A8 is most abundant: the transporter amount is
l11_smct1's and is not made conditional on an epithelial state here.

Compare cytosolic sodium, NAD+, nicotinic acid mononucleotide and
lactate at matched NAPRT as each bath pool is loaded in turn, and with
MCT1 removed. Count two sodium per carboxylate and the nicotinate ring
through bath, cytosol, NaMN, deamido-NAD and NAD+. Implemented, not
exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l06_ldh4 import lactate
from runs.contributions.l08_mct1_pair import butyrate, but_out
from runs.contributions.l10_mct1 import outside as lactate_out
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l10_naprt import nicotinate
from runs.contributions.l11_smct1 import PyruvateSymport, active as transporter
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class MonocarboxylateSymport(PyruvateSymport):
    source = (
        "R-HSA-429749 with PMID 15090606 and PMID 14966140 for human "
        "SLC5A8 carrying small monocarboxylates and short-chain fatty "
        "acids with two Na+ each, and PMID 33353981 for nicotinate "
        "entry to the Preiss-Handler route. Keep every rate of the "
        "l11_smct1 pyruvate form, so the low-occupancy linear regime "
        "and its 0.45/T scale at 3 U outside sodium carry over, and "
        "assume equal scales across cargoes. No competition for the "
        "site is represented; that holds only while total occupancy "
        "stays low."
    )


# Declared here with its starting amount. The bath nicotinate pool is the
# only new stock: lactate and butyrate already have bath and cytosolic
# pools in l10_mct1 and l08_mct1_pair, and nicotinate has a cytosolic
# pool in l10_naprt. It starts empty, a scenario with no vitamin pulse
# rather than an unknown.
outside_nicotinate = cell.stock(cytosol, "nicotinate_outside", U)
parts: tuple[Component, ...] = (
    MonocarboxylateSymport(transporter=transporter, na_o=sodium_out, na_i=sodium_in,
                           outside=outside_nicotinate,
                           cyt=nicotinate).named("l08b_smct1_nicotinate_entry"),
    MonocarboxylateSymport(transporter=transporter, na_o=sodium_out, na_i=sodium_in,
                           outside=lactate_out, cyt=lactate).named("l08b_smct1_lactate_entry"),
    MonocarboxylateSymport(transporter=transporter, na_o=sodium_out, na_i=sodium_in,
                           outside=but_out, cyt=butyrate).named("l08b_smct1_butyrate_entry"),
)
start: dict[Stock, Quantity] = {outside_nicotinate: 0 * U}
