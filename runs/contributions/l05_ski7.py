"""Q15477, Q9Y450 and doi:10.1038/s41586-024-08015-6.
Use cytoplasmic HBS1L variant 3 (SKI7) as the EXO10 to SKI238
bridge. Keep HBS1L-1 in ribosome rescue separate. Assume rapid
concerted assembly of one each, without requiring SKIC2 alone
to bind the bridge. Compare equal inactive SNAI2 pulses across
SKI7 supply for cap production and competing ACTB decay.

Borrow l04_dis3l residual ribosome contact and single ATP opening
cost for an illustrative short-tail substrate. No gene selectivity
inferred. Ordinary clearance competes for the same molecules. Each
new body yields one cap. Count complex in all three protein totals.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import l04_dis3l as ex
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis
from runs.contributions.l05_snai2_expression import inactive


class Ski7Bridge(Component):
    source = __doc__
    bridge: Stock = reads_amount(U)
    helicase: Stock = reads_amount(U)
    nuclease: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    rna: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    phosphate: Stock = reads_amount(U)
    caps: Stock = reads_amount(U)
    bodies: Stock = reads_amount(U)
    # One T unit-input exchange as in SKI assembly. At 1 U assembled
    # and ATP, borrow 1/8 of 0.5/T generic clearance for dilute RNA.
    on = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(1 / T, nonnegative=True)
    activity = parameter(0.125 / T, nonnegative=True)
    join = cycle(rate=on * bridge * helicase * nuclease,
                 per_cycle=[spend(1, bridge), spend(1, helicase), spend(1, nuclease), form(1, assembled)])
    split = cycle(rate=off * assembled,
                  per_cycle=[spend(1, assembled), form(1, bridge), form(1, helicase), form(1, nuclease)])
    digest = cycle(rate=activity * assembled * rna / (1 * U + rna) * atp / (1 * U + atp),
                   per_cycle=[spend(1, rna), spend(1, atp), form(1, adp), form(1, phosphate),
                              form(1, bodies), form(1, caps)], publish_extent=True)


bridge = cell.stock(cytosol, "free_hbs1l3_ski7", U)
assembled = cell.stock(cytosol, "ski238_ski7_exo10", U)
parts: tuple[Component, ...] = (
    Ski7Bridge(bridge=bridge, helicase=ex.ski, nuclease=ex.active, assembled=assembled,
               rna=inactive, atp=ex.energy.atp_c, adp=ex.energy.adp_c, phosphate=ex.ions.phosphate_c,
               caps=ex.cyt.caps, bodies=ex.bodies),
    Access(pool=bridge).named("ski7_access"),
    Access(pool=ex.ski).named("ski238_access"),
    Access(pool=ex.active).named("dis3l_exosome_access"),
    Access(pool=inactive).named("snai2_body_access"),
    synthesis(bridge, 0 * U / T, source="Optional cytosolic SKI7 supply."),
    degradation(bridge, 0.1 / T, source="Borrow 10 T free SKI lifetime."),
)
start: dict[Stock, Quantity] = {bridge: 0 * U, assembled: 0 * U}
