"""R-HSA-9861332 with Q16602 CALCRL and O60895 RAMP2. One CALCRL pool,
three RAMPs, and the glycan state that tells the receptors apart.

The claimed event is adrenomedullin on CALCRL:RAMP2 in the
shear-stress pathway. Both halves are already in the cell: l05_am1
pairs RAMP2 with the shared ER CALCRL of l03_am2, exports it and
couples it to Gs with adrenomedullin, and l11_adm_release makes that
ligand through PIEZO1-dependent secretion of amidated ADM. So this
file does not repeat the binding. It adds the step the event's own
two references carry and the cell lacked.

PMID 9620797 (McLatchie et al., Nature 1998, transfected cells):
RAMPs are required to carry CALCRL to the plasma membrane; RAMP1
brings it out as a mature, terminally glycosylated glycoprotein and
makes it a CGRP receptor, while RAMP2-carried receptors are
core-glycosylated and are adrenomedullin receptors. PMID 10347248
(Fraser et al., Mol Pharmacol 1999, HEK293T): RAMP1, RAMP2 and
RAMP3 all deliver the receptor; RAMP1 gives the terminally
glycosylated mature form that binds CGRP, RAMP2 and RAMP3 give the
immature core-glycosylated form that binds adrenomedullin, and
RAMP2 and RAMP3 receptors could not be distinguished by
adrenomedullin binding, cAMP or SDS-PAGE. Their conclusion is that
the glycosylation state of the receptor tracks its pharmacology.
Chimera results are not modeled.

Limiting free partner: ER CALCRL. One pulse is partitioned between
RAMP1 (l05_cgrp), RAMP2 (l05_am1) and RAMP3 (l03_am2), so a cell
that forms CALCRL:RAMP2 has less CALCRL for the CGRP and AM2
routes. That competition is allocated by the one policy on the
precursor, declared in l05_cgrp, whose ceiling is raised there from
two unit demands to three now that RAMP2 draws on it too.

Step added here: the Golgi-arrived RAMP1 receptor is terminally
galactosylated by the shared short B4GALT1 of l12_lactose, spending
one UDP-galactose and returning one UDP to the Golgi pool, and only
the matured receptor reaches the surface as the CGRP-binding site.
The direct dispatch of l05_cgrp is switched off there so one route
owns that delivery, as l05_am1 switched off the lumped AM2 exchange.
The adrenomedullin receptors keep their existing direct dispatch and
stay core-glycosylated, which is the distinction the references draw.

Second reactions that see the change: the transferase and the
UDP-galactose are the ones that lactose assembly, the mucin ends of
l02_a4gnt and the other Golgi galactose routes use, so maturing
CGRP receptors debits that supply, and the UDP returned feeds the
shared Golgi UDP pool. Downstream, surface CGRP sites and their Gs
coupling now wait on galactose supply, while adrenomedullin
signaling through AM1 and AM2 does not. With CALCRL, CGRP and the
ligand supplied, vary RAMP1 against RAMP2 and compare surface CGRP
sites, AM1 occupancy, active Gs and the Golgi UDP-galactose left for
lactose and mucin. CALCRL is conserved over free precursor, the
three assembly routes, this new mature stage and the surface and
occupied states.

Absorbed or unresolved: one representative terminal galactose per
receptor stands for the whole mature glycan, the replaceable
bookkeeping of l02_a4gnt; sialylation and the N-glycan branches are
not resolved, and no site on CALCRL is assigned. Whether maturation
precedes or follows the last transport step is not resolved by the
references, and is ordered here as Golgi maturation then dispatch.
That the core-glycosylated adrenomedullin receptors are never
matured is a limiting case of the reported difference. No affinity,
rate or copy number is taken from either study. Illustrative, not a
prediction.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l11_copii as coat
from runs.contributions.l03_dystroglycan import udp
from runs.contributions.l05_cgrp import golgi, site
from runs.contributions.l12_lactose import free as b4galt1, gal
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class TerminalMaturation(Component):
    source = (
        "PMID 9620797 and PMID 10347248 for the mature, terminally "
        "glycosylated RAMP1 receptor. Borrow the l02_a4gnt transfer "
        "coefficient of 1/(U² T) for a shared B4GALT1 acting on one "
        "accessible terminus, linear in enzyme, donor and receptor in "
        "the dilute regime. One UDP-galactose per receptor with one "
        "UDP returned. The transferase is read and retained. Metals "
        "and lumenal pH buffered."
    )
    enzyme: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    immature: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    extend = cycle(
        rate=transfer * enzyme * donor * immature,
        per_cycle=[move(1, immature, mature), move(1, donor, spent)],
        publish_extent=True,
    )


mature = cell.stock(cytosol, "cgrp_receptor_golgi_mature", U)
parts: tuple[Component, ...] = (
    TerminalMaturation(enzyme=b4galt1, donor=gal, spent=udp, immature=golgi,
                       mature=mature).named("l05_cgrp_receptor_maturation"),
    # The matured receptor takes the same dispatch the other receptors
    # use. Its one draw is this delivery, so it needs no policy; the
    # Golgi stage gets one in l05_cgrp, where it is declared.
    coat.SurfaceDelivery(arrived=mature, exposed=site).named("l05_mature_cgrp_delivery"),
)
start: dict[Stock, Quantity] = {mature: 0 * U}
