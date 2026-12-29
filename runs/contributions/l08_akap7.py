"""O43687. Select the cardiac long AKAP7 gamma/delta cohort
(PMID 26027516) rather than assigning an alpha isoform effect
to the sarcoplasmic reticulum. Use the labile interaction with
unmarked phospholamban to restrict local PKA action before
escape to bulk. Assume phosphorylation terminates the encounter.

Compare SERCA uptake and PKIG capture at equal resting kinase
and adrenergic drive with varying AKAP7. Keep one anchor and RII
dimer per attached state. Count two catalytic equivalents in holo
and half-loaded states and two cAMP per loaded regulatory chain.
One ATP becomes ADP for each PLN Ser16 phosphate. Hold scaffolds
stable during the pulse. Local kinase loss goes to bulk, where
l03_pkig handles deactivation.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l03_pkig as bulk
from runs.contributions.l11_akap79 import AnchoredRelease
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ReticularPhosphorylation(Component):
    source = (
        "Borrow l11_akap79 RII assembly and activation. Approximate "
        "targeting with a local 1 T mean dwell and fourfold gain over "
        "bulk PLN 0.25/(U² T) during that dwell. No inferred copy "
        "number or change of intrinsic catalytic efficiency."
    )
    local: Stock = reads_amount(U)
    soluble: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    escape = parameter(1 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    diffuse = flow(source=local, target=soluble, rate=escape * local, publish_total=True)
    mark = cycle(rate=transfer * local * free * donor,
                 per_cycle=[move(1, free, marked), move(1, donor, spent)], publish_extent=True)


anchor, holo, partial, spent, local = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "long_akap7_rii", "long_akap7_r2c2", "long_akap7_r2c2_camp2",
        "long_akap7_r2_camp4", "sr_local_active_pka_alpha",
    )
)
parts: tuple[Component, ...] = (
    AnchoredRelease(anchor=anchor, idle=bulk.resting, holo=holo, half=partial, spent=spent,
                    signal=bulk.camp, catalytic=local).named("akap7_release"),
    ReticularPhosphorylation(local=local, soluble=bulk.active, free=bulk.monomer,
                             marked=bulk.modified, donor=bulk.atp_c, spent=bulk.adp_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
