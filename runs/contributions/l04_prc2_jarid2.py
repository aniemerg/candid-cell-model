"""JARID2 joins the AEBP2 core, giving PRC2.2 its recruiting subunit.

Reactome R-HSA-212252 (release 99, nucleoplasm): Polycomb Repressive
Complex 2 is recruited to chromatin, with EZH1 or EZH2 and SUZ12 as
the core and AEBP2, JARID2 and MTF2 as the subunits that bring it
there. Its references (PMIDs 20123894, 20075857, 20974918 and
23431328) are the JARID2 and accessory-subunit literature; none was
read beyond the event, so nothing here is taken from them as a rate,
an affinity or an occupancy, and the direction is Reactome's.

What was here and what is new. l07_aebp2 exchanges AEBP2 for PHF19 on
the EZH2 core and writes H3K27 me1, me2 and the terminal mark with
that AEBP2-containing core, which l04_prc2_dnmt3a now also carries
DNMT3A on. AEBP2 and JARID2 occupy the same complex, PRC2.2, so
JARID2 is added here as a further subunit of that core rather than as
an alternative to AEBP2. Free nuclear JARID2 is declared here with one
supply and one loss, and nowhere else; supply is zero by default, as
for the stimulatory AEBP2 pool it joins.

Model. One JARID2 binds the AEBP2-containing core reversibly, and
both return on release. The resulting complex writes the same three
H3K27 transfers at the same coefficient, so JARID2 is a second
chromatin-engaged form of one enzyme rather than a faster one: what it
changes is how much core is engaged, not how fast each is.

Which partner limits, and what sees it. JARID2 limits while its supply
is small, and the AEBP2 core above that, since the core itself comes
from an exchange that returns PHF19. Every core JARID2 holds is one
that the AEBP2 exchange cannot return to the PHF19 form and one that
cannot carry DNMT3A in l04_prc2_dnmt3a, so recruitment by JARID2 and
de novo DNA methylation by the same complex are alternatives. Both
forms draw the same nuclear SAM as every other methyltransferase and
both deplete the same unmarked H3K27 pool, whose terminal mark UTY,
KDM6B and the KDM6A of l04_mll3_partners erase. Count each held unit
once in JARID2 and in core totals.

Assumed. A 1:1 contact with the 1/(U T) encounter and 2 T residence
used for other nuclear contacts, and the 0.3/(U² T) transfer
coefficient and distributive steps of l07_aebp2, borrowed whole.
Treating the JARID2 complex as exactly as active as the core without
it is the conservative reading: the subunit is reported to stimulate,
but no factor was read here, so none is applied. MTF2, the third
subunit the event lists, and EZH1 as the alternative catalytic
subunit have no pools: unknown, not zero. Nucleosome and DNA contacts
are not resolved, so recruitment is represented as the subunit being
on the complex rather than as a site. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l07_aebp2 import AebpTransfer, active, me1, me2
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_kmt2a import sah, sam
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, marked, nucleus, unmarked
from runs.protein_turnover import degradation, synthesis


class Jarid2Contact(NucleosomeContact):
    source = (
        "R-HSA-212252 names JARID2 among the subunits that recruit PRC2, "
        "and it shares PRC2.2 with AEBP2. Assume a 1:1 contact with the "
        "core, 1/(U T) encounter and 2 T residence, as for other nuclear "
        "contacts. No measured affinity."
    )


class Jarid2Transfer(AebpTransfer):
    source = (
        "R-HSA-212252. The JARID2-bearing complex writes the same H3K27 "
        "transfers as the core without it: the 0.3/(U² T) coefficient "
        "and distributive steps of l07_aebp2, borrowed whole. No "
        "stimulation factor is applied, since none was read."
    )


jarid2, complexed = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_jarid2", "ezh2_core_aebp2_jarid2",
))
# The AEBP2-containing core keeps its one policy in l07_aebp2, nuclear
# SAM its own in l07_kmt2a and the H3K27 states theirs in l07_uty and
# l07_aebp2. Contact and loss draw free JARID2, so its policy is owned
# here; the complex is retained by catalysis, so only its release draws it.
parts: tuple[Component, ...] = (
    synthesis(jarid2, 0 * U / T, source="Optional JARID2 input, zero by default as for AEBP2."),
    degradation(jarid2, 0.05 / T, source=(
        "Assume the 20 T free lifetime l07_aebp2 gives AEBP2. "
        "Core-bound JARID2 is exempt.")),
    Jarid2Contact(reader=jarid2, free=active, bound=complexed).named("l04_prc2_jarid2_contact"),
    *(Jarid2Transfer(enzyme=complexed, site=site, product=product, donor=sam,
                     spent=sah).named("l04_prc2_jarid2_" + step)
      for step, site, product in (
          ("mono", unmarked, me1), ("di", me1, me2), ("tri", me2, marked),
      )),
    RemodelerAccess(pool=jarid2).named("l04_free_jarid2_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
