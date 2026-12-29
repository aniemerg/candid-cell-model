"""R-HSA-3000074. Exported cobalamin is bound by apo-transcobalamin outside.

PMID 16537422 (Wuerges 2006): human holo-transcobalamin holds one
cobalamin buried between its two domains. PMID 19897579
(Beedholm-Ebsen 2010): cells export free cobalamin, MRP1 (ABCC1)
carries it in ATP-dependent vesicle transport, and Mrp1 knockout
mice have low plasma cobalamin with intestinal accumulation.

l10_tcn2 starts from a holo-transcobalamin pulse with no origin.
Give it one. Cytosolic free cobalamin released by ABCD4 can leave
through surface ABCC1. Outside, one apo-TCN2 binds one cobalamin
and becomes the holo carrier that CD320 and LRP2 already take up.
Whichever of apo-TCN2 and exported cobalamin is scarcer limits
carrier formation, and the receptors see the result. MMACHC inside
competes with export for the same cytosolic cobalamin.

Outside stocks are location tags on the cytosol inventory, as in
l10_tcn2. They stand for the adjacent fluid, not whole-body plasma.
The export step is the minimal form of the separate ABCC1 event.
It is included because the binding has no cell-connected source
without it.

Compare MMACHC loading and CD320 uptake at equal lysosomal B12
with and without surface ABCC1 and apo-TCN2. Total cobalamin adds
the outside free and carrier-bound forms. Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l08_mrp1 import active as abcc1
from runs.contributions.l09_abcd4 import exported as cobalamin
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l10_tcn2 import carrier
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class CirculatingCapture(Component):
    source = (
        "PMID 19897579 and 16537422. Directions and the 1:1 complex "
        "are measured. No rate is transferred. Borrow the l08_mrp1 1/T "
        "maximum and 1 U ATP midpoint. Assume a 1 U cobalamin midpoint, "
        "one ATP per exported cobalamin, no competition with the other "
        "MRP1 substrates at low occupancy, 1/(U T) binding outside and "
        "no release from the carrier before uptake. Haptocorrin binding "
        "outside is not resolved. The pump is retained. Water buffered."
    )
    pump: Stock = reads_amount(U)
    inside: Stock = reads_amount(U)
    outside: Stock = reads_amount(U)
    apo: Stock = reads_amount(U)
    holo: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    half = parameter(1 * U, within=(0.001, 1000))
    binding = parameter(1 / (U * T), nonnegative=True)
    export = cycle(rate=turnover * pump * atp / (1 * U + atp) * inside / (half + inside),
                   per_cycle=[move(1, inside, outside), move(1, atp, adp), form(1, pi)],
                   publish_extent=True)
    bind = cycle(rate=binding * apo * outside,
                 per_cycle=[spend(1, apo), spend(1, outside), form(1, holo)],
                 publish_extent=True)


free_out = cell.stock(cytosol, "outside_free_cobalamin", U)
apo = cell.stock(cytosol, "external_apo_tcn2", U)
parts: tuple[Component, ...] = (
    CirculatingCapture(pump=abcc1, inside=cobalamin, outside=free_out, apo=apo, holo=carrier,
                       atp=atp_c, adp=adp_c, pi=phosphate_c).named("l08_tcn2_circulating_capture"),
    Access(pool=apo).named("l08_external_apo_tcn2_access"),
    # Apo-TCN2 comes from other cells. Its arrival is an explicit
    # input with zero default, and its loss stands for clearance.
    synthesis(apo, 0 * U / T, source="Optional apo-TCN2 arrival from other cells. Zero is a default."),
    degradation(apo, 0.1 / T, source="Assume 10 T clearance of unbound apo-TCN2."),
)
start: dict[Stock, Quantity] = {free_out: 0 * U, apo: 0 * U}
