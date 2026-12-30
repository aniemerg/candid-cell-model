"""Q6NUK1 RHEA:65840. PMID 15123600 carrier reconstitution.
Choose the ATP-Mg (0.2 mM) and phosphate (1.64 mM) apparent Km
entries instead of ATP alone (0.33 mM) or AMP (0.97 mM).
PMID 28350015 supports activation from the intermembrane face.
Follow initial import into a matrix with available phosphate.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_cardiac import calcium
from runs.contributions.l03_pdpr import mg
from runs.contributions.l07_slc41a1 import mg_in
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, atp_m
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_respiration import phosphate
from runs.expression_inventory import matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


def carrier_model(midpoint):
    class MgATPImport(Component):
        source = (
            "Assume rapid IMS equilibration. Approximate transient MgATP "
            "by ATP*Mg/(1 U + ATP + Mg), bounded by each stock. Take "
            "1 mM/U locally. Assume half gating at unit external Ca, no "
            "net Ca flux and one swap per T at saturation. Limit combined "
            "cytosolic Mg removal with SLC41A1 to 2/T."
        )
        carrier: Stock = reads_amount(U)
        ca: Stock = reads_amount(U)
        external_mg: Stock = reads_amount(U)
        internal_mg: Stock = reads_amount(U)
        external_atp: Stock = reads_amount(U)
        internal_atp: Stock = reads_amount(U)
        external_pi: Stock = reads_amount(U)
        internal_pi: Stock = reads_amount(U)
        turnover = parameter(1 / T, nonnegative=True)
        half = parameter(midpoint, nonnegative=True)
        kpi = parameter(1.64 * U, nonnegative=True)
        _complex = external_mg * external_atp / (1 * U + external_mg + external_atp)
        exchange = cycle(
            rate=turnover * carrier * ca / (1 * U + ca) * _complex / (half + _complex)
                 * internal_pi / (kpi + internal_pi),
            per_cycle=[move(1, external_mg, internal_mg), move(1, external_atp, internal_atp),
                       move(1, internal_pi, external_pi)],
            publish_extent=True,
        )


    return MgATPImport


MgATPImport = carrier_model(0.2 * U)
active = cell.stock(matrix, "active_slc25a24", U)
transport = MgATPImport(carrier=active, ca=calcium, external_mg=mg_in, internal_mg=mg,
                        external_atp=atp_c, internal_atp=atp_m, external_pi=phosphate_c,
                        internal_pi=phosphate).named("apc1_exchange")

# Q9BV35 RHEA:65840, PMID 15123600 reconstitution. ATP-Mg Km
# 0.22 mM, distinct from free ATP 0.31 mM and AMP 1.3 mM. Borrow
# APC1 Pi term and Ca response only as illustrative approximations.
# Compare a unit pulse of active inserted APC2 against its absence
# at matched APC1. Each additional swap draws the same finite Pi.
apc2 = cell.stock(matrix, "active_slc25a23", U)
second = carrier_model(0.22 * U)(carrier=apc2, ca=calcium, external_mg=mg_in, internal_mg=mg,
                     external_atp=atp_c, internal_atp=atp_m, external_pi=phosphate_c,
                     internal_pi=phosphate).named("apc2_exchange")
# PMID 29449567 Data 2 row 4404, primary human nondividing hepatocytes.
# Mean of 58.946 and 50.927 h. Assume active inserted fraction
# follows total gene product with 10 min/T locally.
loss = 0.693147 / (54.9365 * 6 * T)
parts: tuple[Component, ...] = (
    Access(pool=mg_in).named("cytosolic_magnesium_access"),
    transport, second,
    synthesis(apc2, 0 * U / T, source="No replenishment in pulse comparison."),
    degradation(apc2, 0.05 / T, source="Assume active APC2 lifetime 20 T."),
    synthesis(active, loss * (1 * U), source="Balance unit active APC1."),
    degradation(active, loss, source="Hepatocyte half-life proxy above."),
)
# Compare at matched calcium with APC1 turnover disabled. Each swap
# raises matrix adenylate inventory by one, delivering magnesium to
# the PDPR pathway while withholding one Pi from ATP synthesis.
start: dict[Stock, Quantity] = {active: 1 * U, apc2: 0 * U}


from runs.contributions.l09_turnover import Access as SharedDemand

# The same finite stock now serves multiple demands.
parts = (*parts,
    SharedDemand(pool=apc2).named("bl_l03_slc25a24_apc2_access"),
)
