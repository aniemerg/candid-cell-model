"""c-Cbl tags itself, which costs the cell its EGFR sorting capacity.

R-HSA-8848829 (Reactome release 99, PTK6 regulates RTKs and their effectors
AKT1 and DOK1): CBL autoubiquitinates, citing PMID 23352614. The RING
ligase that marks receptors for sorting also marks itself, and that
self-tagging is how its own amount falls.

l12_spry2 keeps the signal-competent c-Cbl that ubiquitinates SPRY2 and
EGFR, l09_grb2_cbl brings it to the receptor through GRB2 and l09_cbl_cin85
carries the sorted cargo on. Its loss was a plain first-order term. Add the
documented route: a charged UBE2D package of l09_uba1 is moved onto the
ligase itself and the shared proteasome of l09_turnover digests the tagged
form, leaving the free pool smaller.

So the cell now pays for receptor sorting with the ligase as well as the
cargo, the self-tagging competes with SPRY2 and EGFR for the same charged
donor, and the proteasome gains another client. The c-Cbl cohort is optional
and starts at zero, so the default cell is unchanged, and the first-order
loss in l12_spry2 now stands for the routes that need no donor.

The reaction is written on the free ligase: whether the receptor-bound form
tags itself as readily is not resolved. One package stands for the chain and
no deubiquitinase is added, so the tagged form only goes forward.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l08_pex5l_tag import e2
from runs.contributions.l09_erad import Delivery
from runs.contributions.l09_turnover import Access, Process, free
from runs.contributions.l09_uba1 import charged
from runs.contributions.l12_spry2 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class LigaseSelfTagging(Component):
    source = (
        "R-HSA-8848829 with PMID 23352614 for the reaction. No rate is "
        "reported. Borrow the 1/(U² T) transfer that l12_spry2 uses for its "
        "own clients, with the enzyme as both catalyst and substrate, so at "
        "unit donor the self-tagging runs on the same scale as receptor "
        "tagging. One charged package stands for the chain and leaves as "
        "the free enzyme."
    )
    ligase: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    discharged: Stock = reads_amount(U)
    tagged: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    self_tag = cycle(rate=transfer * ligase * ligase * donor,
                     per_cycle=[move(1, ligase, tagged), move(1, donor, discharged)],
                     publish_extent=True)


tagged, busy, products = (
    cell.stock(cytosol, name, U) for name in (
        "ubiquitinated_c_cbl", "proteasome_c_cbl", "c_cbl_peptide_equivalents",
    )
)
# The ligase, the charged donor, the discharged E2 and the proteasome
# capacity keep their declarations, starting amounts and policies with their
# owners, l12_spry2, l09_uba1, l08_pex5l_tag and l09_turnover.
parts: tuple[Component, ...] = (
    LigaseSelfTagging(ligase=active, donor=charged, discharged=e2,
                      tagged=tagged).named("l09_c_cbl_self_tagging"),
    Delivery(extracted=tagged, available=free, occupied=busy).named("l09_deliver_c_cbl"),
    Process(bound=busy, free=free, products=products).named("l09_process_c_cbl"),
    Access(pool=tagged).named("l09_ubiquitinated_c_cbl_access"),
)
# Each tagged or proteasome-bound unit counts one c-Cbl with its package.
# The square in the rate counts one ligase as catalyst and one as substrate.
start: dict[Stock, Quantity] = {s: 0 * U for s in (tagged, busy, products)}
