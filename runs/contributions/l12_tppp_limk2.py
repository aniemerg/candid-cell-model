"""UPB-O94811-P53671. Active LIMK2 also marks TPPP and restrains bundling.

PMID 22328514 (Heng et al. 2012, J Cell Sci 125:1579; mitotic HeLa
cells, read from the full text). TPPP binds LIMK1 and LIMK2 in
pull-downs (Fig. 4B) and both kinases phosphorylate it in vitro
(Fig. 4C, active-mimic kinases). LIMK2 knockdown, ROCK inhibition or
C3 transferase raise astral microtubules, active LIMK2 reverses the
drug effect (Fig. 3), and TPPP knockdown removes the excess (Fig. 5D,
E) and corrects spindle misorientation after LIMK2 loss (Fig. 6). So
RhoA, ROCK and LIMK2 hold TPPP in check.

Thr505-phosphorylated LIMK2 of l12_limk2 marks free TPPP of l12_tppp
into the marked pool of l12_tppp_limk1, using one ATP. Reset, loss
and what the marked form cannot do stay with that module. With less
active LIMK2 more TPPP stays free and bridges polymer footprints in
l01_tppp_bundle, the direction of the knockdown result.

Compare bundled polymer pairs and mobile HDAC6 across active LIMK2 at
fixed TPPP, with LIMK1 absent. TPPP phosphorylation in cells was not
measured in the paper. Loss of TPPP from the spindle after LIMK2
knockdown (Fig. 5A, B) is not modeled, and astral and spindle polymer
are not told apart: the shared polymer stands for both.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l12_limk2 import active
from runs.contributions.l12_tppp import free
from runs.contributions.l12_tppp_limk1 import marked


class SecondKinaseMark(Component):
    source = (
        "PMID 22328514 Fig. 4C, qualitative in vitro transfer. No "
        "rate, site or stoichiometry was taken from it. One phosphate "
        "per TPPP and the l12_tppp_limk1 transfer of 1/(U² T) in "
        "active kinase, substrate and ATP are assumed, equal for the "
        "two kinases. Cofilin and destrin do not compete for LIMK2 "
        "here, the dilute substrate limit of l12_limk2."
    )
    kinase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=transfer * kinase * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)


parts: tuple[Component, ...] = (
    SecondKinaseMark(kinase=active, plain=free, marked=marked,
                     atp=atp_c, adp=adp_c).named("l12_tppp_limk2_phosphorylation"),
)
# No new stock. The kinase is read and kept.
start: dict[Stock, Quantity] = {}
