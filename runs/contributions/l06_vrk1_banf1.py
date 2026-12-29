"""R-HSA-2993898, VRK1 phosphorylates BANF1. l11_ankle2 runs the
opposite step, PP2A removing those phosphates so the dimer can bridge
chromatin to lamin A and emerin, and it says what is missing: it
assumes low VRK1 and supplies the phosphorylated dimer as a starting
cohort with no maker. This adds the kinase, so the mark can be put on
as well as taken off.

Enzyme and molecular form: active VRK1 on the dephosphorylated BANF1
dimer, which is also the form that builds the bridge. What
distinguishes the changed form downstream: only the unphosphorylated
dimer assembles with lamin A and emerin at chromatin in l11_ankle2, so
phosphorylation is what keeps BANF1 off chromatin during envelope
breakdown and the ANKLE2-anchored PP2A is what reverses it at exit.
Two phosphates per dimer, matching the two that module releases, so
the two steps close a cycle: a dimer can be marked, unmarked, and
marked again at the cost of two ATP each time.

VRK2 is left out, not set to zero, and so is the VRK1 autoregulation
and its own cell-cycle control: the kinase here is a supplied cohort,
off by default, so the existing comparisons are unchanged until it is
supplied.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l11_ankle2 import dimer, marked
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class BafPhosphorylation(Component):
    source = (
        "R-HSA-2993898 with PMID 15546916, 16371512 and 17170708 as its "
        "references, as recalled and not re-read here: VRK1 "
        "phosphorylates BANF1 on its N-terminal serine and threonine, "
        "which releases it from DNA and from the LEM-domain proteins, "
        "and PMID 22770216 is the ANKLE2 paper l11_ankle2 already "
        "cites for the reverse. No rate is reported. Borrowed: the "
        "1/(U U T) unit-pool transfer this cell uses for nuclear "
        "kinases, as in l10_lbr_s71. Assumed: both phosphates go on in "
        "one effective event, matching the two that PP2A removes "
        "there, with ATP read at unit scale and magnesium buffered, "
        "and the kinase retained. Whether the two sites go on in order "
        "is not resolved."
    )
    kinase: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(rate=activity * kinase * dimer * atp,
                 per_cycle=[move(1, dimer, marked), move(2, atp, adp)], publish_extent=True)


# Owned here: active VRK1. Both BANF1 dimer forms keep their owner
# (l11_ankle2), where the dephosphorylated pool gets its policy with this
# change, and the adenylates keep l10_exchange.
kinase = cell.stock(nucleus, "active_vrk1", U)
parts: tuple[Component, ...] = (
    BafPhosphorylation(kinase=kinase, dimer=dimer, marked=marked, atp=atp_c,
                       adp=adp_c).named("l06_vrk1_banf1_phosphorylation"),
    Access(pool=kinase).named("l06_vrk1_active_access"),
    synthesis(kinase, 0 * U / T, source="Optional VRK1 cohort. This cell makes none by default."),
    degradation(kinase, 0.1 / T, source="Borrow the 10 T nuclear lifetime used for ANKLE2."),
)
start: dict[Stock, Quantity] = {kinase: 0 * U}
