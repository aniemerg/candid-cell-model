"""A TFAP2C homodimer on the EGFR promoter opposes ZGPAT repression.

Reactome R-HSA-8874789 (release 99, nucleoplasm): the TFAP2C
homodimer binds the EGFR gene promoter. De Andrade et al. 2016 (Mol
Cancer Ther 15:503, PMID 26832794): EGFR is regulated by TFAP2C in
luminal breast cancer. Park et al. 2015 (Oncogene 34:6071, PMID
25772240) reports the role of Tcfap2c in mammary tumorigenesis and
growth. Neither abstract gives an element, an occupancy, a fold
change or a rate.

New stock. TFAP2C (AP-2 gamma) had none: this cell carried only
TFAP2A, whose dimer runs the CDH1, TGFA, CGA, ESR1 and VEGFA
contacts. Free nuclear TFAP2C is declared here with one supply and
one loss, and nowhere else. Supply is zero by default, as for free
TFAP2A, so the route is silent until the cohort is supplied.

Reused stocks. The target is the EGFR promoter of l07_zgpat, which
ZGPAT with NuRD represses and whose vacant weight feeds the one
EGFR message; that message has its decay there. Both the promoter
and the gene stay conditional: l07_zgpat starts them at zero, and
this module does not change that, so it adds a second route on the
same cohort rather than a new gene.

Model. Two free TFAP2C make one homodimer reversibly, with the
pairing and release values l07_tfap2a uses for the TFAP2A dimer.
The dimer takes a vacant promoter with the open-chromatin gate, and
the occupied promoter transcribes at the background completion
share. So the promoter has three fates: vacant and weakly
productive, ZGPAT:NuRD-bound and silent, or TFAP2C-bound and
productive.

What changes. TFAP2C and ZGPAT compete directly for the same vacant
promoter, so supplying the dimer both adds its own output and
denies the repressor its substrate. More EGFR message means more
EGFR protein, so more EGF-bound receptor dimers, more of the ERRFI1
holding of l05_errfi1 and more receptor available to its partners.
Each dimer on the promoter is two TFAP2C withheld from further
dimer formation. Sum the vacant, repressed and TFAP2C states for
the promoter, and count two monomer equivalents in either dimer
state.

Assumed. One dimer per promoter, the 1/(U T) pairing and 0.5/T
release of the TFAP2A dimer, and the open-dependent 1/(U T)
encounter with 2 T residence used for other promoters: the
regulation is measured, these rates are not. The occupied promoter
is given the same background share as a vacant one rather than a
multiple, since no fold change is available; the effect here is
therefore the denial of the repressor's substrate plus an equal
second productive state, a conservative reading. TFAP2A:TFAP2C
heterodimers, which the related events list, are not formed: the
two pools stay separate, which is unknown rather than zero. No
particular element position in the promoter is claimed.
Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac, protein_turnover as pt
from runs.contributions import l07_zgpat as gene, transcription as tx
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l04_nkx28 import PromoterBinding
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class Tfap2cDimer(Component):
    source = (
        "R-HSA-8874789 names a TFAP2C homodimer. Borrow the 1/(U T) "
        "pairing and 0.5/T release of the TFAP2A dimer in l07_tfap2a, "
        "whose association absorbs the identical-reactant symmetry "
        "factor. No measured affinity."
    )
    free: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pairing = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    join = cycle(rate=pairing * free * free, per_cycle=[spend(2, free), form(1, dimer)])
    split = cycle(rate=release * dimer, per_cycle=[spend(1, dimer), form(2, free)])


class Tfap2cSite(PromoterBinding):
    source = (
        "PMID 26832794: EGFR is regulated by TFAP2C. One dimer per "
        "promoter equivalent. Borrow the open-dependent 1/(U T) "
        "encounter and 2 T residence used for other promoters."
    )


class Tfap2cEgfrOutput(MNTTemplate):
    source = (
        "PMID 26832794, direction only. Give the occupied promoter the "
        "same background completion share as a vacant one: no fold "
        "change is available, so no multiple is claimed."
    )


tfap2c, dimer, occupied = states = tuple(cell.stock(nucleus, key, U) for key in (
    "free_tfap2c", "tfap2c_homodimer", "egfr_promoter_tfap2c_dimer",
))
# The vacant EGFR promoter gains a second draw here, so its one policy
# is added in its owner's file, l07_zgpat, and the EGFR message keeps
# its decay there. Pairing and loss draw free TFAP2C, and separation
# and promoter binding draw the dimer: both are owned here. The
# occupied state is drawn only by its own release.
parts: tuple[Component, ...] = (
    pt.synthesis(tfap2c, 0 * U / T, source="Optional TFAP2C input, zero by default as for TFAP2A."),
    pt.degradation(tfap2c, 0.1 / T, source=(
        "Borrow the 10 T free lifetime l07_tfap2a assumes for TFAP2A. "
        "Dimerised and promoter-bound TFAP2C is exempt.")),
    Tfap2cDimer(free=tfap2c, dimer=dimer).named("l04_tfap2c_dimerisation"),
    Tfap2cSite(free=dimer, vacant=gene.available, bound=occupied, opened=ac.opened,
               closed=ac.closed).named("l04_egfr_tfap2c_binding"),
    Tfap2cEgfrOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                     available=occupied, message=gene.message).named("l04_egfr_tfap2c_output"),
    RemodelerAccess(pool=tfap2c).named("l04_free_tfap2c_access"),
    RemodelerAccess(pool=dimer).named("l04_tfap2c_homodimer_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
