"""ERK-sensitive retention of a paxillin-bearing adhesion.

PMID 24694988 links EPLIN to paxillin in mesangial cells and ERK
signaling to redistribution and adhesion loss. PMC2169166 supports
ERK phosphorylation reducing C-terminal F-actin binding in fibroblasts.
Assume the IPP-bearing PXN subset participates. Test a limiting case
where tethering prevents joint disassembly until bridge detachment.

Compare beta1 return at equal EPLIN and varying active ERK2. Held
retains one joint, one EPLIN and two ACTB. Marked retains one EPLIN,
one phosphate and one ACTB through the pulse. The other ACTB returns
to polymer, without monomer release. No degradation inferred.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.destinations import filament
from runs.contributions.l01_lima1 import bridge
from runs.contributions.l01_parva_pxn import joint
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dusp7 import active, atp_c, adp_c
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class AdhesionRetention(Component):
    source = (
        "Borrow EPLIN contact 1/(U T) and 2 T residence. Assume one "
        "effective transfer suffices for release at 1/T with unit "
        "active ERK2 and ATP. Site multiplicity remains unresolved."
    )
    bundle: Stock = reads_amount(U)
    adhesion: Stock = reads_amount(U)
    tether: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    residual: Stock = reads_amount(U)
    polymer: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    bind = cycle(rate=capture * bundle * adhesion,
                 per_cycle=[move(1, bundle, tether), spend(1, adhesion)])
    detach = cycle(rate=off * tether, per_cycle=[move(1, tether, bundle), form(1, adhesion)])
    remodel = cycle(rate=transfer * kinase * atp * tether,
                    per_cycle=[move(1, tether, residual), form(1, adhesion),
                               form(1, polymer), move(1, atp, adp)], publish_extent=True)


held = cell.stock(cytosol, "eplin_bridge_pxn_ipp_beta1", U)
marked = cell.stock(cytosol, "erk_marked_eplin_one_actb", U)
parts: tuple[Component, ...] = (
    AdhesionRetention(bundle=bridge, adhesion=joint, tether=held, kinase=active,
                      atp=atp_c, adp=adp_c, residual=marked, polymer=filament),
    Access(pool=bridge).named("eplin_bridge_access"),
    Access(pool=held).named("eplin_pxn_access"),
)
start: dict[Stock, Quantity] = {held: 0 * U, marked: 0 * U}
