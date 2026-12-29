"""UPM-Q6NUT3. mTORC1 phosphorylates MFSD12 Thr254 to fill lysosomal cystine.

PMID 37751742 (2023, human breast cancer cells, abstract and UniProt
Q6NUT3 read): mTORC1 phosphorylates Thr254 of MFSD12 directly, and a
T254A mutant loses MFSD12 function. MFSD12 raises lysosomal cyst(e)ine
stores, and cystinosin (CTNS) releases them to keep glutathione up
under oxidative stress. mTORC1 inhibition also acidifies lysosomes and
so activates CTNS.

l09_mfsd12 started with carrier that was always active. Its active pool
is now the Thr254-phosphorylated form. New carrier arrives resting on
the lysosome, surface mTORC1 from l06_gator turns it on, and a
phosphatase turns it off. Import of the CTH-derived cysteine pool, the
lysosomal cystine made from it and the return through CTNS and TRP14
therefore depend on mTORC1. Give a pulse of resting MFSD12, luminal
disulfide and cysteine, then remove surface mTORC1 and compare stored
cystine and cytosolic cysteine. Count MFSD12 as resting plus active,
with one phosphate on the active form.

The site changes activity, not location. The mTORC1 effect on the proton
pump is not added, so CTNS responds only to the existing acid pool. The
carrier starts at zero and the default cell is unchanged. Implemented,
not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l06_gator import active as mtorc1
from runs.contributions.l08_zinc import lysosome
from runs.contributions.l09_mfsd12 import active
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Thr254Switch(Component):
    source = (
        "PMID 37751742 for the kinase and site, no rate read. Assume the "
        "1/(U U T) mTORC1 scale of l05_bdnf_s6 at unit ATP and the 0.5/T "
        "dephosphorylation of l09_raptor. Treat the unphosphorylated form "
        "as unable to transport. The abstract says T254A inhibits function "
        "without giving a residual, so zero is an assumption."
    )
    kinase: Stock = reads_amount(U)
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    phosphorylate = cycle(rate=activity * kinase * resting * atp,
                          per_cycle=[move(1, resting, active), move(1, atp, adp)], publish_extent=True)
    dephosphorylate = cycle(rate=reset * active, per_cycle=[move(1, active, resting), form(1, pi)])


resting = cell.stock(lysosome, "resting_mfsd12", U)
parts: tuple[Component, ...] = (
    Thr254Switch(kinase=mtorc1, resting=resting, active=active, atp=atp_c, adp=adp_c,
                 pi=phosphate_c).named("l09_mfsd12_t254"),
    Access(pool=resting).named("l09_resting_mfsd12_access"),
    synthesis(resting, 0 * U / T, source="Optional lysosomal cohort, moved here from l09_mfsd12."),
    degradation(resting, 0.1 / T, source="Same 10 T loss as active MFSD12 in l09_mfsd12."),
)
start: dict[Stock, Quantity] = {resting: 0 * U}
