"""Leucine-dependent availability of a finite cargo message cohort.

Use cytosol for the cytoplasmic face of the lysosome. All starting amounts
and rates are synthetic. Compare the same positive LAT2 message pulse at
different GATOR1 supply. Follow cargo starts, conserving accessible plus
repressed message, Rag heterodimers and mTORC1 separately.
"""

from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions import l11_lat2 as cargo
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class RagSwitch(Component):
    source = (
        "CPX-6226 Description and PMID 23723238, GATOR1 accelerates RagA/B "
        "GTP hydrolysis. PMID 26449471 measured Sestrin2 leucine Kd 20 µM. "
        "Assume 1 U LAT2 leucine represents 100 µM locally. Use unoccupied "
        "sensor fraction to scale GAP activity via implicit GATOR2. Other "
        "nutrients permissive, Rag partners and nucleotide exchange pooled."
    )
    # Lead decision, 29 December 2026, recorded rather than applied.
    # l06b_sesn_gator2 resolved this lumped leucine term into a real
    # sestrin-GATOR2 sensor and showed that the dependence now exists
    # twice: the 0.2 U/(leucine + 0.2 U) factor below and the resolved
    # relay, which reaches Rag loading through the l08_castor1 gate, both
    # say low leucine inhibits mTORC1 and their magnitudes add. That
    # module states the exact replacement, a control on turn_off that
    # divides this factor out and substitutes the resolved GATOR2 term,
    # with the l08_castor1 gate on reload retired at the same time. It is
    # left unapplied here for the reason it gives: the two forms disagree
    # at t=0, where leucine is zero and this factor is 1 while all GATOR2
    # is free, so the swap moves the default of the Rag and mTORC1 hub
    # that GATOR1, DEPDC5, KICSTOR, SLC38A9, the RagC arm and mTORC1
    # recruitment all sit downstream of. Nothing in this run is executed,
    # so the swap cannot be checked here; make it in a run that can
    # exercise the hub, and retire the reload gate in the same change.
    leucine: Stock = reads_amount(U)
    gap: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    hydrolysis = parameter(2 / (U * T), nonnegative=True)
    loading = parameter(0.4 / T, nonnegative=True)
    turn_off = flow(
        source=gtp, target=gdp, rate=hydrolysis * gap * gtp * (0.2 * U) / (leucine + 0.2 * U),
        publish_total=True,
    )
    reload = flow(source=gdp, target=gtp, rate=loading * gdp)


class CargoAccess(Component):
    source = (
        "CPX-6226 Description, active Rags recruit mTORC1. Assume fast "
        "surface exchange without resolving site occupancy, sufficient "
        "Rheb and ATP. Pool downstream cap access via 4E-BP into reversible "
        "initiation competence (PMID 22552098, mTOR-sensitive translation "
        "in mouse fibroblasts). Sensitivity of this cargo is hypothetical. "
        "Existing engagements finish independently of cap state."
    )
    signal: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    message: Stock = reads_amount(U)
    repressed: Stock = reads_amount(U)
    recruitment = parameter(2 / (U * T), nonnegative=True)
    departure = parameter(0.5 / T, nonnegative=True)
    opening = parameter(2 / (U * T), nonnegative=True)
    closing = parameter(0.5 / T, nonnegative=True)
    recruit = flow(source=soluble, target=active, rate=recruitment * signal * soluble)
    leave = flow(source=active, target=soluble, rate=departure * active)
    enable = flow(source=repressed, target=message, rate=opening * active * repressed)
    repress = flow(source=message, target=repressed, rate=closing * message)


gator1 = cell.stock(cytosol, "assembled_gator1", U)
gtp = cell.stock(cytosol, "rag_ab_gtp", U)
gdp = cell.stock(cytosol, "rag_ab_gdp", U)
soluble = cell.stock(cytosol, "soluble_mtorc1", U)
active = cell.stock(cytosol, "surface_active_mtorc1", U)
repressed = cell.stock(cytosol, "repressed_surface_protein_mrna", U)
supply = synthesis(gator1, 0.025 * U / T, source="Effective GATOR1 production and assembly.")
loss = degradation(gator1, 0.05 / T, source="Slow loss balanced initially by supply.")
switch = RagSwitch(leucine=cargo.leucine, gap=gator1, gtp=gtp, gdp=gdp)
access = CargoAccess(
    signal=gtp, soluble=soluble, active=active, message=cargo.message, repressed=repressed,
)
parts: tuple[Component, ...] = (supply, loss, switch, access)
# Conserved assembled mTORC1 and Rag pools approximate slow turnover over the pulse.
start: dict[Stock, Quantity] = {
    gator1: 0.5 * U, gtp: 0.5 * U, gdp: 0.5 * U, soluble: 0.5 * U, active: 0.5 * U,
    repressed: 0 * U,
}
