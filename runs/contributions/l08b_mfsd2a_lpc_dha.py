"""R-HSA-8865637. MFSD2A flips LPC (22:6) inward with one sodium.

The Reactome record names one cargo, lysophosphatidylcholine 22:6
(ChEBI:64567), with Na+ on both sides and the plasma membrane between
them. The existing l12_mfsd2a took the same transporter but chose
LPC-palmitate, to match the 1-acyl cohort that PNPLA6 was shown to
hydrolyse. The DHA-carrying species in the record is therefore a
distinct step, and it is the one the cargo matters for: circulating LPC
is the chemical carrier for docosahexaenoate, which the brain does not
make for itself.

Evidence by kind. Measured: PMID 24828044 (Nguyen et al. 2014, Nature)
showed sodium-dependent LPC transport by Mfsd2a, a requirement for an
acyl chain of at least fourteen carbons, and loss of brain DHA without
it; PMID 26945070 (Quek et al. 2016) supports the inward flipping
motion rather than an aqueous pore; PMID 26005868 (Guemez-Gamboa et al.
2015) found inactivating MFSD2A mutations in a lethal human microcephaly
syndrome, which is the human evidence that this transport is needed,
while the transport assays themselves are mouse protein. Borrowed: the
whole kinetic form and its constants come from the LpcUptake class in
l12_mfsd2a, instantiated here rather than copied, so the DHA species
moves on the same borrowed one-sodium stoichiometry, the same 1 T
uptake time at 3 U external sodium and 1 U transporter, and the same
2 T mean delay to the ER-accessible pool. No separate measurement is
claimed for this cargo. Assumed: that the two LPC species do not
compete for the transporter. Each reads the same MFSD2A stock
independently, so with both pools loaded the combined uptake capacity
is overstated; they do compete for sodium, which is shared.

What changes and who sees it. The source is the extracellular LPC (22:6)
pool declared here, the destination the inner leaflet and then the
ER-accessible pool, and they move in opposite directions. One sodium
moves with each lipid, so external sodium falls and cytosolic sodium
rises, which is what the Na+/K+-ATPase in l10_nak answers at ATP cost;
the LPC-palmitate route in l12_mfsd2a draws on the same gradient. The
transporter is read, not consumed, and returns to its outward state;
l12_mfsd2a owns its stock, its surface arrival and its loss, so raising
or removing MFSD2A there changes both cargoes at once.

What uses the delivered cargo. PNPLA6 (NTE) releases the acyl chain
from an ER-accessible LPC, and this file routes the DHA species through
the same enzyme by instantiating the LpcHydrolysis class of l12_pnpla6
with the same er_pnpla6_active stock and the same glycerophosphocholine
head-group ledger. The released acid is the free docosahexaenoate pool
declared in l11_alox12, which until now had no producer at all and was
only a competitor term. With it supplied, ALOX12 oxygenation of free
DHA and the maresin route in l10_alox12_maresin have a substrate, and
ALOX12 arachidonate oxygenation slows as the two acids share one site.
PNPLA6 comes from translation in l12_pnpla6, so ribosome competition
there now also sets the rate of DHA release.

Extrapolations and omissions. PMID 18706436, the basis of l12_pnpla6,
measured LPC-16:0 and LPC-18:0; applying the same activity to a
hexaenoic LPC extends GO:0004622 beyond what was measured, and the
class is first order in substrate, so the two LPC species do not
compete for the enzyme either. Replace both rates with one shared
saturable site when either pool is large. Reacylation of LPC (22:6)
into membrane phosphatidylcholine by an LPCAT is the other known fate
and is not included: the split between hydrolysis and reacylation is
unknown here, not zero, and l06_lpcat2 acylates only the 1-acyl pool.
Albumin, which carries circulating LPC, is not modelled; the
extracellular pool starts at 1 U as an illustrative pulse on the local
scale of l12_pnpla6, not a plasma concentration.

Compare cytosolic sodium, ER-accessible LPC (22:6), free DHA and
12S-HPETE at matched ALOX12 as the PNPLA6 message varies, including
zero. Count the C22 chain across the extracellular, leaflet,
ER-accessible and free pools plus the l10_alox12_maresin products, and
one glycerophosphocholine per released acid. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, U
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.contributions.l11_alox12 import dha
from runs.contributions.l12_mfsd2a import LpcUptake, active as transporter
from runs.contributions.l12_pnpla6 import LpcHydrolysis, active as nte, gpc
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


# Declared here with their starting amounts. The outer pool lumps the
# extracellular region of the record with the outward-facing leaflet
# state, since PMID 26945070 describes a flip rather than a pore, so
# there is no separate aqueous intermediate to count.
outer = cell.stock(cytosol, "outside_lpc_dha", U)
inner = cell.stock(cytosol, "inner_lpc_dha", U)
accessible = cell.stock(cytosol, "er_lpc_dha", U)
parts: tuple[Component, ...] = (
    LpcUptake(active=transporter, outer=outer, inner=inner, accessible=accessible,
              outside=sodium_out, inside=sodium_in).named("l08b_mfsd2a_dha_uptake"),
    LpcHydrolysis(enzyme=nte, substrate=accessible, head=gpc,
                  acid=dha).named("l08b_pnpla6_dha_release"),
)
start: dict[Stock, Quantity] = {outer: 1 * U, inner: 0 * U, accessible: 0 * U}
