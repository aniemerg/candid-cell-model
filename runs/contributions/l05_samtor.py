"""Q1RMZ1 SAMTOR. Low S-adenosylmethionine docks the sensor on GATOR1.

Gu et al. 2017 (PMID 29123071, Science 358:813, HEK-293T cells and
purified protein). Measured there: SAMTOR binds SAM with Kd about 7 µM;
SAM dissociates SAMTOR from GATOR1; methionine starvation lowers SAM
below that Kd and promotes the SAMTOR-GATOR1 association, which needs
KICSTOR; mTORC1 signaling then falls in a SAMTOR- and GATOR1-dependent
way. Tang et al. 2022 (PMID 35776786) give the structural basis of SAM
occupancy.

Physical interaction, resolved here as material: SAM-free SAMTOR and
free GATOR1 form a counted 1:1 complex on the KICSTOR scaffold. GATOR1
in the complex leaves the free pool that l06_gator, l09_lychos,
l09_wdr24 and l09_depdc5 read.

Change in activity, NOT measured at the GAP step: no in vitro RagA/B
GTPase assay with SAMTOR-bound GATOR1 is cited. The demonstrated effect
is on mTORC1 output. Assume the docked GATOR1 escapes the leucine
(GATOR2) restraint that l06_gator applies to free GATOR1. `relief`
scales that assumption. At relief 0 docking is an interaction with no
change in the GAP law. At relief 1 docked GATOR1 hydrolyzes Rag-GTP at
the unrestrained l06 rate whatever the leucine level, so methionine
starvation can turn Rags off in leucine-replete cells as observed.

Follow methionine (l10_mat2a) to SAM, SAMTOR docking, Rag-GTP and the
surface mTORC1 of l06_gator. All amounts and rates are illustrative and
untested. SAH competition for the same site is not resolved.
"""

from cellmodel import (
    Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter,
    reads_amount, spend,
)
from runs.contributions.l06_gator import gator1, gdp, gtp
from runs.contributions.l07_kmt2a import sam
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_kicstor import kicstor
from runs.contributions.l11_lat2 import leucine
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SamtorSensing(Component):
    source = (
        "Q1RMZ1 GO:1904047 IDA and GO:0034198 IDA, PMID 29123071. "
        "Measured: SAM Kd about 7 µM on purified SAMTOR. Assumed: the "
        "4 U starting donor pool of l07_kmt2a is methionine-replete and "
        "eightfold above Kd, so Kd 0.5 U (about 14 µM per U). SAM "
        "occupancy is in rapid equilibrium and sensor sites, far below "
        "donor copy number, do not deplete the shared pool. The pool is "
        "named nuclear but exchanges rapidly and serves cytosolic users. "
        "Borrowed: 1 T encounters at unit partners and 2 T residence "
        "from l09_lychos, KICSTOR half-scale 0.25 U from l10_kicstor, "
        "GAP constant 2/(U T) and 0.2 U leucine half-response from "
        "l06_gator. Assumed: SAM-bound sensor leaves GATOR1 at 4/T."
    )
    donor: Stock = reads_amount(U)
    sensor: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    emptied: Stock = reads_amount(U)
    kd = parameter(0.5 * U, within=(0.001, 1000))
    half = parameter(0.25 * U, within=(0.001, 1000))
    docking = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ejection = parameter(4 / T, nonnegative=True)
    hydrolysis = parameter(2 / (U * T), nonnegative=True)
    restraint = parameter(0.2 * U, within=(0.001, 1000))
    relief = parameter(1, within=(0, 1))
    # Only the SAM-free fraction of the soluble sensor is competent. The
    # scaffold term repeats l10_kicstor so docking stops without KICSTOR.
    dock = cycle(
        rate=docking * sensor * gap * kd / (kd + donor) * scaffold / (scaffold + half),
        per_cycle=[move(1, sensor, docked), spend(1, gap)],
        publish_extent=True,
    )
    detach = cycle(
        rate=release * docked,
        per_cycle=[move(1, docked, sensor), form(1, gap)],
    )
    # SAM added to the isolated complex dissociates it (PMID 29123071),
    # so the donor also acts on docked sensor. Saturates with occupancy.
    eject = cycle(
        rate=ejection * docked * donor / (kd + donor),
        per_cycle=[move(1, docked, sensor), form(1, gap)],
        publish_extent=True,
    )
    # (restraint + relief * leucine) / (leucine + restraint) is the l06
    # free fraction plus the relieved part of the restrained fraction.
    # Docked GATOR1 already sits on KICSTOR, so no second access factor.
    turn_off = flow(
        source=loaded, target=emptied,
        rate=hydrolysis * docked * loaded * (restraint + relief * signal) / (signal + restraint),
        publish_total=True,
    )


free = cell.stock(cytosol, "samtor_soluble", U)
held = cell.stock(cytosol, "samtor_gator1_kicstor_docked", U)
sensing = SamtorSensing(
    donor=sam, sensor=free, gap=gator1, scaffold=kicstor, docked=held,
    signal=leucine, loaded=gtp, emptied=gdp,
).named("l05b_samtor_sensing")
# No Translation makes SAMTOR. Supply enters the soluble form. Both forms
# retire at one coefficient so sensor lifetime does not depend on SAM.
# Retiring the complex removes its GATOR1 too, at the same 0.05/T that
# l06_gator gives free GATOR1, so docking neither shields nor exposes it.
supply = synthesis(
    free, 0.05 * U / T,
    source="Assumed supply of folded SAMTOR balancing loss at 1 U total. Abundance not measured here.",
)
loss = degradation(free, 0.05 / T, source="Borrow illustrative GATOR1 lifetime of 20 T.")
complex_loss = degradation(
    held, 0.05 / T,
    source="Assumed whole-complex retirement at the l06_gator GATOR1 coefficient.",
)
parts: tuple[Component, ...] = (
    sensing, supply, loss, complex_loss,
    Access(pool=free).named("l05b_samtor_soluble_access"),
    Access(pool=held).named("l05b_samtor_docked_access"),
)
# Start undocked. At 4 U SAM about 1% of the sensor docks within a few T.
start: dict[Stock, Quantity] = {free: 1 * U, held: 0 * U}
