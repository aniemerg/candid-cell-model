"""R-HSA-9932447 to R-HSA-9727479. A productive use of the completed scaffold.

PMID 30343899, modular mammalian BAF assembly. Use SMARCE1 and SMARCB1
already committed in l07_cbaf_scaffold, followed by ARID1A or ARID1B
and DPF2. Select the shared ACTL6A, ACTB, BCL7, SS18 and SMARCA4
module for a non-neuronal cohort. Restrict the net opening assumption
to permissive targets as in the esBAF model.

At matched free module input compare scarce and abundant SMARCB1.
Completed scaffolds draw motor from ncBAF assembly and immobilize
one DPF2 until release. Both routes compete for closed sites and ATP.
Count two SMARCC1 and one each D1, E1, B1, ARID and DPF2 per active
complex. The motor module returns intact without a second supply.
"""
from cellmodel import Component, Quantity, Stock, U
from runs import accessibility as ac
from runs.contributions.l07_cbaf_dpf import decorated
from runs.contributions.l07_esbaf_motor import ModuleDocking, StemCellOpening, atp_c, adp_c, phosphate_c
from runs.contributions.l07_ncbaf import motor
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.nuclear_inventory import cell, nucleus


class CanonicalOpening(StemCellOpening):
    source = "Assume esBAF 0.4/(U² T) effective opening with one ATP equivalent per transition."


active = {}
start: dict[Stock, Quantity] = {}
parts: tuple[Component, ...] = ()
for variant in ("a", "b"):
    name = "cbaf_dpf2_arid1" + variant
    scaffold = decorated[variant, 2]
    assembled = cell.stock(nucleus, name + "_smarca4", U)
    active[variant] = assembled
    start[assembled] = 0 * U
    parts += (
        RemodelerAccess(pool=scaffold).named(name + "_access"),
        ModuleDocking(scaffold=scaffold, partner=motor, assembled=assembled).named(name + "_dock"),
        CanonicalOpening(enzyme=assembled, closed=ac.closed, opened=ac.opened,
                         atp=atp_c, adp=adp_c, phosphate=phosphate_c).named(name + "_open"),
    )
