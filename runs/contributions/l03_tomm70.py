"""O94826 TOMM70 hands a carrier precursor to the TOM pore.

Complex Portal CPX-6121 (human table line 678, ECO:0005547): two each
of TOMM70, TOMM40, TOMM20, TOMM5, TOMM6, TOMM22 and TOMM7. PMID
18331822, PMID 33083003 human core structure, R-HSA-1252240. The
cell already builds the pore from TOMM40, the small TOMs, TOMM22 and
TOMM20 (l03_samm50, l03_tomm7, l03_tomm40) and passes presequence
proteins through it (l03_tom_transit). TOMM70 was absent, and carrier
precursors reached the intermembrane space by a lumped supply.

Human TOMM70 receives carrier precursors with internal targeting
signals from cytosolic Hsp90 and Hsp70 and passes them to the pore
(Young, Hoogenraad and Hartl, Cell 2003). Here the phosphate carrier
SLC25A3 docks on free TOMM70, moves to a free entry site, and leaves
on the intermembrane face for the TIM9:TIM10 slots of l03_slc25a3.
So carriers now compete for the same entry sites as PINK1, TOMM40,
TIMM22 and TIMM23 precursors, and either TOMM70 or pores can limit
matrix phosphate supply. Chaperone ATP use is absorbed, not debited.
Other carriers keep their lumped arrival until routed the same way.

Measured context, primary human hepatocytes, not mapped to U. Niu et
al. PMID 35579278 EV2 Tab3: TOMM40 3.08e5 (row 2934), TOMM20 7.63e5
(row 5794), TOMM22 8.79e5 (row 9415) copies per cell. The barrel is
the scarcest of the three by about 2.5 to 2.9 fold. No TOMM70
estimate was supplied, which is unknown and not zero. Mathieson et
al. PMID 29449567 Data 2 row 4993: TOMM22 119.408 and 110.591 h,
borrowed below for free TOMM70 at the l03_samm50 clock of 10 min/T.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pink1_tom import free
from runs.contributions.l03_slc25a3 import precursor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Tom70Handoff(Component):
    source = (
        "Assumed. Borrow the 1/(U T) capture and 1/T passage of "
        "l03_tom_transit for docking, pore entry and transit, with a "
        "2 T mean residence before an unproductive release. One "
        "precursor per receptor and per entry site. The receptor is "
        "freed at pore entry and the site at release to the IMS face."
    )
    receptor: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    pore: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    passage = parameter(1 / T, nonnegative=True)
    dock = cycle(rate=binding * receptor * cargo,
                 per_cycle=[move(1, cargo, docked), spend(1, receptor)])
    undock = cycle(rate=release * docked,
                   per_cycle=[move(1, docked, cargo), form(1, receptor)])
    enter = cycle(rate=binding * docked * pore,
                  per_cycle=[move(1, docked, engaged), spend(1, pore), form(1, receptor)],
                  publish_extent=True)
    transit = cycle(rate=passage * engaged,
                    per_cycle=[move(1, engaged, delivered), form(1, pore)], publish_extent=True)


receptor, cargo, docked, engaged = (
    cell.stock(cytosol, name, U) for name in (
        "free_tomm70_receptor", "chaperone_bound_slc25a3_precursor",
        "tomm70_docked_slc25a3", "tom_engaged_slc25a3",
    )
)
loss = 0.693147 / (114.9995 * 6 * T)
parts: tuple[Component, ...] = (
    Tom70Handoff(receptor=receptor, cargo=cargo, docked=docked, pore=free, engaged=engaged,
                 delivered=precursor).named("l03_tomm70_slc25a3_handoff"),
    Access(pool=receptor).named("l03_free_tomm70_access"),
    synthesis(receptor, loss * (1 * U), source="Balance unit free receptor. No Translation makes TOMM70."),
    degradation(receptor, loss, source="TOMM22 hepatocyte half-life proxy above. Docked receptor protected."),
    # Moved from l03_slc25a3. Same 0.05 U/T, now delivered to the
    # cytosolic face and covering translation and chaperone binding only.
    synthesis(cargo, 0.05 * U / T, source="Prior carrier supply, now upstream of TOM."),
)
# Illustrative. Lower TOMM70 or hold entry sites with PINK1 and compare
# inserted phosphate carrier and matrix phosphate. Docked counts one
# receptor, engaged one entry site, and each counts one precursor.
start: dict[Stock, Quantity] = {receptor: 1 * U, cargo: 0 * U, docked: 0 * U, engaged: 0 * U}
