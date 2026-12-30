"""R-HSA-194187. ASBT closes the enterohepatic loop the cell left open.

The record is SLC10A2 taking a bile salt and sodium from the
extracellular region into the cytosol, the ileal apical step of bile acid
recycling. The cell has the other family member and not this one:
l08_ntcp builds the hepatic basolateral SLC10A1 with eight conjugates and
two sodium per salt, and l08_oatp1b1 owns the cytosolic conjugate pools
it fills. On the other side l05b_cel_sterol_ester declares the
intestinal luminal taurocholate pool, delivers bile salt into it from the
canalicular pool, and says in as many words that its 0.2/T luminal
removal covers ileal reabsorption and dilution, that no measured
residence is claimed, that enterohepatic return is absent so the pool is
a one-pass supply, and that this is replaceable. This file is that
replacement for the reabsorption half: a real carrier that returns
luminal taurocholate to the cytosolic pool.

Scope. Taurocholate only. The record's cargo is bile salts and acids in
general and ASBT carries the same broad conjugate set as NTCP, but
taurocholate is the only one with a luminal pool in this cell, so the
other seven conjugates of l08_ntcp are left for a later change rather
than given invented luminal baths.

Evidence by kind. Measured: the two-sodium stoichiometry of this
transporter family, which l08_ntcp adopted from
doi:10.1152/physrev.00027.2002 in place of a single sodium, and the
ileal apical localisation and function of SLC10A2 that the record's
references describe (PMID 14699511, PMID 12663868, PMID 12486725, an
overview, a structure-function study and the NCOA-dependent regulation
that the record also annotates). Borrowed: every constant, and
deliberately all from l08_ntcp so the two family members sit on one
scale: the 1/T saturated turnover at unit carrier, the 3 U sodium
midpoint with Hill slope two, and its taurocholate half of 19.8 U on the
1 micromolar per U scale that l08_oatp1b1 sets. No ASBT-specific Km is
converted here; the real affinities of the two carriers differ and that
is the first thing to replace. Assumed: no voltage or pH feedback, as in
l08_ntcp, and one bile salt per two sodium with no counter-ion.

Two things to say about the lumped removal it replaces. First, the
removal in l05b_cel_sterol_ester is not deleted: it also stands for
dilution and for the fraction that is never recovered, and splitting
0.2/T between reabsorption and dilution is not something any measurement
here settles. While ASBT is supplied the two therefore overlap, so a
comparison that attributes recovery to the carrier should set that
clearance to zero; the parameter belongs to its owner and is not changed
from here. Second, that pool had one draw and no allocation policy; with
this uptake it has two, so one policy is added at its declaration there.

What changes and who sees it. Luminal taurocholate and external sodium
fall while cytosolic taurocholate and cytosolic sodium rise, two sodium
per salt, and the uptake stops when either runs out. The Na+/K+-ATPase
in l10_nak answers the sodium load at ATP cost, and every other
sodium-coupled route in the cell draws the same gradient. The bile salt
arrives in the cytosolic taurocholate pool of l08_oatp1b1, which NTCP
also fills and which the canalicular export of l05_taurocholate and the
other hepatobiliary routes draw, so what the gut recovers now reaches the
same pool the liver secretes from, which is what recycling means. The
luminal pool is also read, without being consumed, by the bile-salt
dependent esterase of l05b_cel_sterol_ester, so taking salt out of the
lumen lowers that activation too: the carrier and the esterase now
compete for the same luminal activator, which is a real coupling rather
than a bookkeeping one.

One cell, two tissues. The ileal enterocyte that absorbs and the
hepatocyte that secretes are different cells; here both sit in one
inventory, as they already do for the chylomicron route. The loop closes
the material balance and is not a claim that one cell reabsorbs its own
bile salt. The carrier starts empty with no supply, the convention for a
tissue-restricted protein, so nothing moves until an ileal cohort is
supplied, and the NCOA1 and NCOA2 regulation the record annotates is not
wired: how much carrier there is stays an input.

Compare luminal and cytosolic taurocholate, cytosolic sodium and the
esterase activation at matched canalicular delivery as surface SLC10A2
varies, including zero, and with the lumped luminal clearance set to
zero. Count the salt across canalicular, luminal and cytosolic pools and
two sodium per salt taken in. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l05b_cel_sterol_ester import luminal_bile
from runs.contributions.l08_oatp1b1 import tca
from runs.contributions.l10_nak import sodium_in, sodium_out
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class IlealBileSymport(Component):
    source = (
        "R-HSA-194187 with the family's two sodium per bile salt, the "
        "correction l08_ntcp adopted. Borrow its 1/T saturated turnover "
        "at unit carrier, its 3 U sodium midpoint with Hill slope two "
        "and its 19.8 U taurocholate half on the 1 micromolar per U "
        "scale of l08_oatp1b1, since no ASBT-specific affinity is "
        "converted here. One-way inward drive, no voltage or pH "
        "feedback, no counter-ion, carrier retained."
    )
    carrier: Stock = reads_amount(U)
    lumen: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    no: Stock = reads_amount(U)
    ni: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(19.8 * U, within=(0.001, 1000))
    uptake = cycle(
        rate=turnover * carrier * no * no / (9 * U * U + no * no) * lumen / (half + lumen),
        per_cycle=[move(1, lumen, inside), move(2, no, ni)],
        publish_extent=True,
    )


# Declared here with its starting amount: the ileal apical cohort, empty
# until supplied. Surface labels sit in the cytosol inventory as in
# l08_ntcp.
carrier = cell.stock(cytosol, "apical_slc10a2_sites", U)
parts: tuple[Component, ...] = (
    IlealBileSymport(carrier=carrier, lumen=luminal_bile, inside=tca, no=sodium_out,
                     ni=sodium_in).named("l08b_asbt_taurocholate_uptake"),
    synthesis(carrier, 0 * U / T, source="Conditional ileal cohort, no ongoing delivery."),
    degradation(carrier, 0.1 / T, source="Borrow the l08_ntcp 10 T surface residence."),
)
start: dict[Stock, Quantity] = {carrier: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=carrier).named("bl_l08b_asbt_carrier_access"),
)
