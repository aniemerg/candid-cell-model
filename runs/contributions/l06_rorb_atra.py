"""Q92753 (RORB). l07_rorb already carries RORbeta on the ARNTL
response element with its PGC-1alpha/NRIP1 set and p300. This adds
the one receptor-specific step it leaves out: all-trans retinoate is
an RORbeta ligand that lowers RORbeta, not RORalpha, activity.

At matched RORbeta vary retinoate and compare element-bound RORbeta
still open to cofactors, the shared PGC-1alpha/NRIP1 sets and p300
left for the RORalpha and RORgamma arms, and ARNTL message. A
retinoate-occupied receptor keeps its footprint, so it still excludes
RORalpha and REV-ERBalpha from that element, and takes no cofactor
set. The partner released to the second step is the cofactor supply.
Retinoate is read as a rapidly exchanging ligand at dilute sites and
is not debited, as for the RAR modules of this cell.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l07_rorb import bound
from runs.contributions.l10_aldh1a3 import acid
from runs.nuclear_inventory import cell, nucleus


class RetinoidSilencing(Component):
    source = (
        "PMID 12958591 (Stehlin-Gaon 2003) all-trans retinoic acid "
        "binds the RORbeta ligand-binding domain (mass spectrometry, "
        "scintillation proximity, crystal structure) and inhibits "
        "RORbeta but not RORalpha transcriptional activity. Recalled "
        "from the paper and not re-read here: a submicromolar LBD "
        "affinity and inhibition seen in neuronal cells. Assumed: "
        "1 U midpoint, tenfold above the 0.1 U used for RAR in this "
        "cell because RORbeta binds retinoate more weakly, U not "
        "mapped to molar. Assumed 1/T entry at saturating ligand and "
        "2 T residence, the ligand acts on element-bound receptor "
        "before cofactor capture, and receptors already holding "
        "cofactors return through their own release first."
    )
    occupied: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    half = parameter(1 * U, within=(0.001, 1000))
    on = parameter(1 / T, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    quiet = cycle(rate=on * occupied * ligand / (half + ligand),
                  per_cycle=[move(1, occupied, silent)], publish_extent=True)
    wake = cycle(rate=off * silent, per_cycle=[move(1, silent, occupied)])


# Owned here: the retinoate-occupied footprint. Element-bound RORbeta
# keeps its owner (l07_rorb) and its one policy (arntl_rorb_access).
# Count silent toward RORbeta and toward occupied ARNTL elements.
silent = cell.stock(nucleus, "arntl_ror_beta_retinoate", U)
parts: tuple[Component, ...] = (
    RetinoidSilencing(occupied=bound, ligand=acid, silent=silent).named("l06_rorb_retinoid_silencing"),
)
start: dict[Stock, Quantity] = {silent: 0 * U}
