"""GP-O96008-0070585. A BAP31:TOM40 bridge takes entry sites and passes NDUFS4.

PMID 31206022 (Namba 2019, Sci Adv, human cells; abstract read) reports
that the ER membrane protein BAP31 forms an ER-mitochondria bridging
complex with mitochondrial proteins including TOM40, that this complex
stimulates translocation of NDUFS4 from the cytosol into mitochondria,
and that disrupting it lowers complex I activity and oxygen consumption
through less NDUFS4 reaching the organelle.

Both partners are already in this cell. l03_pink1_tom owns the available
TOM entry sites that l03_tom_transit, the presequence routes and PINK1
all draw on, and l02_bcap31 owns the ER BAP31 sites, so far only as a
VAMP3 chaperone. NDUFS4 arrives in l03_ndufs4 by an effective import
that absorbed translocation entirely.

Here free BAP31 and a free TOM entry site form a reversible bridge, and
a cytosolic NDUFS4 chain crosses on that bridge into the matrix pool
that seals the N module. The bridge is retained across passages.

What another component sees. A bridge holds one TOM entry site out of
the pool, so ER contact competes with every other precursor for entry,
and BAP31 contact sites compete with its VAMP3 chaperone cycle. When
NDUFS4 goes this way rather than through the effective import of
l03_ndufs4, its arrival depends on both partners, and through the
sealing step on complex I, respiration and ATP.

The effective import in l03_ndufs4 is kept, as for the other explicit
precursor cohorts in this cell, so the default cell is unchanged, and
the cytosolic cohort starts empty with no supply of its own. The other
mitochondrial partners of that complex, the stress-sensing role and
any TOM receptor specificity are named and not implemented. NDUFS4 is
conserved: each passage moves one chain. Implemented, not executed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_bcap31 import site
from runs.contributions.l03_ndufs4 import ndufs4
from runs.contributions.l03_pink1_tom import free as pore
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class ContactBridge(Component):
    source = (
        "PMID 31206022 for the complex and for the direction of its "
        "effect; it gives no rate or site count. Assumed: one BAP31 per "
        "entry site, formation 1/(U T) and a 2 T bridge, the capture and "
        "residence scale of the other outer-membrane contacts here, so "
        "about two thirds of a unit of each partner is bridged at unit "
        "amounts. Both partners return intact when the bridge parts."
    )
    bap31: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    bridge: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    form_bridge = cycle(rate=on * bap31 * pore,
                        per_cycle=[spend(1, bap31), spend(1, pore), form(1, bridge)],
                        publish_extent=True)
    part = cycle(rate=off * bridge,
                 per_cycle=[spend(1, bridge), form(1, bap31), form(1, pore)])


class BridgedTranslocation(Component):
    source = (
        "PMID 31206022 shows the bridge stimulates NDUFS4 translocation; "
        "no rate is reported. Assumed 1/(U T), the entry-site capture "
        "rate of l03_pink1_tom, with passage lumped into the same step, "
        "and no crossing without a bridge, a limiting case: the paper "
        "reports less translocation on disruption, not none. The bridge "
        "is read and retained, so one bridge can pass many chains."
    )
    bridge: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    passage = parameter(1 / (U * T), nonnegative=True)
    cross = cycle(rate=passage * bridge * cargo,
                  per_cycle=[move(1, cargo, delivered)], publish_extent=True)


bridge = cell.stock(cytosol, "bap31_tom40_contact_bridge", U)
cargo = cell.stock(cytosol, "cytosolic_ndufs4_chain", U)
parts: tuple[Component, ...] = (
    ContactBridge(bap31=site, pore=pore, bridge=bridge).named("l03b_bap31_tom40_bridge"),
    BridgedTranslocation(bridge=bridge, cargo=cargo,
                         delivered=ndufs4).named("l03b_bridged_ndufs4_entry"),
    Access(pool=bridge).named("l03b_contact_bridge_access"),
    Access(pool=cargo).named("l03b_cytosolic_ndufs4_access"),
    synthesis(cargo, 0 * U / T, source="Optional cytosolic NDUFS4 cohort. The effective matrix import stays in l03_ndufs4."),
    degradation(cargo, 0.05 / T, source="Assumed 20 T for an unimported chain, the scale used for other waiting precursors."),
)
# BAP31 sites and TOM entry sites keep their owners' policies in
# l02_bcap31 and l03_pink1_tom. Illustrative: supply a cytosolic NDUFS4
# cohort and compare sealed complex I sets and other precursor import
# with the bridge present and with its formation switched off.
start: dict[Stock, Quantity] = {bridge: 0 * U, cargo: 0 * U}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_ndufs4 = measured_lifetime("NDUFS4", cargo)
parts = life_ndufs4.renew(parts)
start.update(life_ndufs4.start)
