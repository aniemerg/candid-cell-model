"""The TNRC6A:AGO2:miRNA complex shuttles between cytosol and nucleus.

Reactome R-HSA-5578966 (release 99, cytosol to nucleoplasm):
TNRC6A:AGO2:miRNA is transported into the nucleus. The Reactome
summation states that TNRC6A has both a nuclear localisation signal
and a nuclear export signal that let it shuttle, that the complex is
transported in by an unknown importation mechanism, and that TNRC6A
is exported by Exportin 1. Nishi et al. 2013 (RNA 19:17, PMID
23150874): human TNRC6A is an Argonaute-navigator protein for
miRNA-mediated gene silencing in the nucleus, and the AGO2-TNRC6A
interaction affects silencing activity there. No rate or partition
is given in the abstract.

Reused stocks. The cargo is the cytosolic TNRC6A:AGO2:miR-26 complex
of l04_tnrc6a_ago2, whose pairing and silencing of the CDC6 message
already draw on it. The export machinery is the XPO1 pore of
l08_cby1, which the RITA1:RBPJ exit of l08_rita1 also uses: available
XPO1, nuclear Ran-GTP, the RANBP2 scaffold and the stripped carrier
states.

Model. Import is one lumped first-order step, because the source
itself gives no mechanism: no carrier is invented and none is
debited. Export is the measured Exportin 1 route, modelled as
l08_rita1 does: one XPO1 and one Ran-GTP carry the nuclear complex
to a cytosolic carrier state, then RANBP2 strips it, returning the
intact complex to the cytosolic pool and the carrier to the pore
states where its Ran-GTP is hydrolysed.

Source, destination and what they see. The two steps move the same
complex in opposite directions: import lowers the cytosolic pool, so
its recruitment of AGO2 to the CDC6 message falls and the free
loaded AGO2 of l05_ago2 is released from TNRC6A more slowly, while
the nuclear pool rises. Export restores both. Because TNRC6A is
supplied only as the optional input of l04_limd1, a nuclear share is
TNRC6A withheld from the LIMD1 route on MECP2 message as well. The
recycled carrier is XPO1 itself: each passage takes one XPO1 and one
Ran-GTP from the pool that the Chibby:CTNNB1 and RITA1:RBPJ exits
compete for, and returns the carrier through the same stripping and
hydrolysis, so heavy export elsewhere slows this one.

What uses the delivered cargo. Nothing nuclear yet. The nuclear
guide targets Nishi et al. report are not in this cell, which is
unknown rather than zero, so the nuclear complex is a reserve that
cytosolic silencing and guide turnover cannot reach until it is
exported. The separate first-order return of bare nuclear loaded
AGO2 in l04_ipo8_import absorbed this route before it was modelled;
it is left as it stands, since it carries AGO2 that arrived without
TNRC6A through importin-8, a different cargo.

Assumed. Import at 0.2/T, a fifth of the export association, so the
complex is mostly cytosolic at rest: the direction is measured, the
partition is not. Export borrows the 1/(U² T) transit and 1/(U T)
stripping of l08_rita1. One complex per carrier. TNRC6B and TNRC6C,
the other paralogs, and guides other than miR-26 are not carried
here: unknown, not zero. Implemented without a run.
"""
from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend,
)
from runs.contributions import l08_cby1 as pore
from runs.contributions.l04_tnrc6a_ago2 import bound as cytosolic
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NavigatorImport(Component):
    source = (
        "R-HSA-5578966: the complex is transported into the nucleus by "
        "an unknown importation mechanism, through the NLS of TNRC6A "
        "(PMID 23150874). No carrier is named in the source, so none is "
        "debited. Assume one lumped first-order step at 0.2/T, a fifth "
        "of the export association. Not measured."
    )
    outside: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    entry = parameter(0.2 / T, nonnegative=True)
    enter = flow(source=outside, target=inside, rate=entry * outside, publish_total=True)


class NavigatorExport(Component):
    source = (
        "R-HSA-5578966: TNRC6A is exported by Exportin 1, through its "
        "NES (PMID 23150874). Borrow the 1/(U² T) XPO1 and Ran-GTP "
        "transit and the 1/(U T) RANBP2 stripping of l08_rita1, one "
        "complex per carrier. No rate is measured."
    )
    inside: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    ran: Stock = reads_amount(U)
    arrived: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    stripped: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    transit = parameter(1 / (U * U * T), nonnegative=True)
    removal = parameter(1 / (U * T), nonnegative=True)
    carry = cycle(rate=transit * inside * receptor * ran,
                  per_cycle=[move(1, inside, arrived), spend(1, receptor), spend(1, ran)],
                  publish_extent=True)
    strip = cycle(rate=removal * arrived * scaffold,
                  per_cycle=[move(1, arrived, outside), form(1, stripped)], publish_extent=True)


inside = cell.stock(nucleus, "nuclear_tnrc6a_ago2_mir26", U)
arrived = cell.stock(cytosol, "xpo1_ran_gtp_tnrc6a_ago2_mir26", U)
# XPO1, nuclear Ran-GTP, RANBP2 and the stripped carrier keep their
# policies with the pore of l08_cby1 and l05_xpot. The cytosolic
# complex gains a second draw here, so its one policy is added in its
# owner's file, l04_tnrc6a_ago2. Import and export draw the nuclear
# pool, owned here, and only stripping draws the carrier state.
parts: tuple[Component, ...] = (
    NavigatorImport(outside=cytosolic, inside=inside).named("l04_tnrc6a_ago2_import"),
    NavigatorExport(inside=inside, receptor=pore.xpo1, ran=pore.ran_gtp, arrived=arrived,
                    scaffold=pore.ranbp2, stripped=pore.stripped,
                    outside=cytosolic).named("l04_tnrc6a_ago2_export"),
    RemodelerAccess(pool=inside).named("l04_nuclear_tnrc6a_ago2_access"),
)
start: dict[Stock, Quantity] = {inside: 0 * U, arrived: 0 * U}
