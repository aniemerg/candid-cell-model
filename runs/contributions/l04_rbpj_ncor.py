"""NICD1 displaces the NCOR co-repressor from RBPJ.

Reactome R-HSA-1912388 (release 99, nucleoplasm): NICD1 displaces
the co-repressor complex (NCOR1 or NCOR2, HDACs, TBL1X, TBL1XR1 and
others) from RBPJ (CSL). Kao et al. 1998 (Genes Dev 12:2269, PMID
9694793), cultured mammalian cells: before induction CBF1/RBP-J
binds a co-repressor complex containing SMRT (NCOR2) and HDAC1
through its repression domain, and activated Notch disrupts that
complex. The abstract gives no affinity, occupancy or rate.

Already present. l05_notch3 lets free repression-competent RBPJ
(the pool of l07_ptov1) join imported NICD1 and MAML1 in one pooled
step, and says nothing of the co-repressor that RBPJ carries before
the signal. This file adds that carried state and its displacement.

Model. Free RBPJ and the shared nuclear NCOR1 unit (l10_ppara, the
pool PPARA, LXR, REV-ERB, SETD5 and other holds draw) pair
reversibly. NICD1 with MAML1 takes the co-repressor-held RBPJ into
the existing NICD1:RBPJ:MAML1 ternary and frees the NCOR1 unit in
the same event, so RBPJ, NICD1, MAML1 and NCOR1 are each counted
once. The ternary then docks, expires and meets CDK8 as before.

What limits. Without signal the hold fills to the smaller of RBPJ
and NCOR1 and nothing leaves by displacement: released NICD1 is the
limiting input. Each displacement returns one NCOR1 to the shared
pool, so a NICD1 pulse both raises ternary for the NOTCH3, HES1,
HEY1 and MYC promoters and gives the other NCOR1 clients more
co-repressor. The standing hold withdraws RBPJ from PTOV1, L3MBTL3,
BEND6 and RITA1 pairing and NCOR1 from the nuclear receptor holds.
Sum rbpj_ncor1 into both RBPJ and NCOR1 totals.

Assumed. NCOR1 stands for the whole co-repressor, a paralog of the
measured SMRT partner and a listed alternative. HDAC and TBL1
members are not debited: their state is unknown here, not zero.
The phospho-SMRT:HDAC3 cohort of l07_pp4 is a pulse without supply
and is not drawn here. The
1/(U T) contact and 2 T residence are those of other nuclear
contacts. Displacement borrows the 1/(U U T) pooled import and
capture of l05_notch3, so a held RBPJ is as available to NICD1 as a
free one: the measured point is that Notch disrupts the complex,
not that the co-repressor slows capture. Promoter-bound RBPJ keeps
the separate PTOV1, L3MBTL3 and BEND6 states and is not stripped
here. Implemented without a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l05_notch3 as n
from runs.contributions.l07_hmgn3 import NucleosomeContact
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l10_ppara import ncor
from runs.nuclear_inventory import cell, nucleus


class CorepressorCarriage(NucleosomeContact):
    source = (
        "PMID 9694793: unsignalled CBF1/RBP-J carries a SMRT and HDAC1 "
        "co-repressor. NCOR1 stands for the complex. Assume a 1:1 "
        "pair, 1/(U T) contact and 2 T residence. No measured affinity."
    )


class NicdDisplacement(Component):
    source = (
        "R-HSA-1912388; PMID 9694793: activated Notch disrupts the "
        "RBP-J co-repressor complex. One NICD1 and one MAML1 take one "
        "held RBPJ into the l05_notch3 ternary and free one NCOR1. "
        "Borrow that module's 1/(U U T) pooled import and capture."
    )
    nicd: Stock = reads_amount(U)
    maml: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    corepressor: Stock = reads_amount(U)
    entry = parameter(1 / (U * U * T), nonnegative=True)
    displace = cycle(
        rate=entry * nicd * maml * held,
        per_cycle=[spend(1, nicd), spend(1, maml), spend(1, held),
                   form(1, ternary), form(1, corepressor)],
        publish_extent=True,
    )


held = cell.stock(nucleus, "rbpj_ncor1", U)
parts: tuple[Component, ...] = (
    CorepressorCarriage(reader=ncor, free=n.rbpj, bound=held).named("l04_rbpj_ncor1_carriage"),
    NicdDisplacement(nicd=n.domain, maml=n.maml, held=held, ternary=n.complexed,
                     corepressor=ncor).named("l04_nicd1_ncor1_displacement"),
    # Release and displacement both draw the held pair, owned here.
    # MAML1 takes its one policy with its owner, l05_notch3.
    RemodelerAccess(pool=held).named("l04_rbpj_ncor1_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U}
