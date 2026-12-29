"""Optional nuclear PCNA clamp cohort at a paused replication fork.

Reactome R-HSA-8943041 selects UBE2B:RAD18 and a mono-K164-Ub ring.
Supply such rings explicitly, distinct from unloaded postreplicative
clamps. PMID 22904075 reports predominantly en bloc chain transfer in
a purified human system. Follow the curated mono-Ub route for one K63
extension only. No inference of dominant route, repair outcome or speed.
Reuse nuclear UBA1 for UBE2N loading, competing with RAD6A on H2B.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_ube2a import RAD6Charging, e1, ubiquitin, atp_c, amp, ppi
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class Ubc13Loading(RAD6Charging):
    source = (
        "Borrow RAD6A effective UBA1 charging for preassembled UBE2N:UBE2V2. "
        "One free Ub and one ATP to AMP and PPi per loaded UBE2N."
    )


class ClampExtension(Component):
    source = (
        "Assume one eligible subunit per trimer, one RAD18:UBE2B pair "
        "and one charged UBC13:MMS2 per HLTF encounter. Lump recruitment "
        "at unit supply in 1 T as for H2B marking. Borrow 1/T transfer "
        "scale from UBE2D1. Release all proteins except marked PCNA."
    )
    ligase: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    ring: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    bound: Stock = reads_amount(U)
    empty: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * U * T), nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    assemble = cycle(
        rate=binding * ligase * partner * ring * charged,
        per_cycle=[spend(1, ligase), spend(1, partner), spend(1, ring), spend(1, charged),
                   form(1, bound)],
        publish_extent=True,
    )
    extend = cycle(
        rate=activity * bound,
        per_cycle=[move(1, bound, marked), form(1, ligase), form(1, partner), form(1, empty)],
        publish_extent=True,
    )


hltf = cell.stock(nucleus, "active_hltf", U)
partner = cell.stock(nucleus, "rad18_ube2b", U)
ring = cell.stock(nucleus, "monoub_k164_pcna", U)
empty = cell.stock(nucleus, "ube2n_ube2v2", U)
charged = cell.stock(nucleus, "ub_ube2n_ube2v2", U)
bound = cell.stock(nucleus, "hltf_pcna_rad18_ubc13_complex", U)
marked = cell.stock(nucleus, "k63_diub_k164_pcna", U)
charging = Ubc13Loading(e1=e1, free=empty, ub=ubiquitin, atp=atp_c, charged=charged, amp=amp, ppi=ppi)
extension = ClampExtension(ligase=hltf, partner=partner, ring=ring, charged=charged,
                           bound=bound, empty=empty, marked=marked)
parts: tuple[Component, ...] = (
    charging, extension,
    *(rule for enzyme, label in ((hltf, "hltf"), (partner, "rad18_ube2b"), (empty, "ubc13")) for rule in (
        Access(pool=enzyme).named(label + "_access"),
        synthesis(enzyme, 0 * U / T, source="Optional assembled pulse, no ongoing supply."),
        degradation(enzyme, 0.05 / T, source="Borrow RAD6A lifetime, engaged units protected."),
    )),
)
# Supply three enzyme pools and mono-Ub rings. Count one Ub in ring
# and charged, two in bound and marked. Each bound ring reserves all factors.
start: dict[Stock, Quantity] = {s: 0 * U for s in (hltf, partner, ring, empty, charged, bound, marked)}
