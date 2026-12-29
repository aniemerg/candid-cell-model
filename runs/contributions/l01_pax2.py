"""PAX2/PTIP-dependent AVPR2 output in a renal medullary context.

Q02962. doi:10.1152/ajprenal.00371.2020 reports PAX2/PTIP promoter
association in mouse and human kidney. Resolve their cooperative
increment only. Reserve 0.01 U background Pol II weight as in MNT.
Assume permissive chromatin and one binding unit each. Promoter and
factors are conserved during this comparison.

At fixed vasopressin and Gs, vary PTIP then compare ribosome demand
and cyclase response. Include precursor, free and bound surface V2R
in translated receptor balance plus free receptor losses. Count AVP
in free and bound pools. Do not infer tissue water transport.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, proportional, reads_amount, share
from runs import accessibility as ac
from runs.contributions import l10_vipr1 as vip, transcription as tx, translation as tr
from runs.contributions.l04_mnt import MNTTemplate
from runs.contributions.l07_pbaf import RemodelerAccess
from runs.contributions.l07_zgpat import ZipCapture
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation


class PaxRecruitment(ZipCapture):
    source = "Borrow ZIP cooperative 1 T capture at unit inputs and 2 T residence for PAX2 and PTIP."


class ReceptorOutput(MNTTemplate):
    source = "Assume productive PAX2/PTIP occupancy with rapid processing and message export."


class SurfaceDelivery(Component):
    source = (
        "Lump competent folding and secretory delivery into a 2 T "
        "mean delay. Allow 2/T free receptor use for ligand and loss."
    )
    precursor: Stock = reads_amount(U)
    surface: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(surface, capacity=limit * surface, grant=proportional)
    transit = parameter(0.5 / T, nonnegative=True)
    deliver = flow(source=precursor, target=surface, rate=transit * precursor)


class V2Exchange(vip.PeptideExchange):
    source = (
        "PMIDs 33664408 and 33742150 support AVP-V2R-Gs coupling. "
        "Borrow VIPR1 rates at unit inputs. Assume negligible receptor "
        "internalization over the ligand pulse."
    )


pax, ptip, promoter, occupied = (
    cell.stock(nucleus, name, U) for name in ("pax2", "ptip", "avpr2_promoter", "avpr2_pax2_ptip")
)
message, inactive, engaged, precursor, surface, avp, bound = (
    cell.stock(cytosol, name, U) for name in (
        "avpr2_mrna", "inactive_avpr2_mrna", "avpr2_ribosomes", "nascent_avpr2",
        "free_avpr2_surface", "extracellular_avp", "avp_avpr2_surface",
    )
)
parts: tuple[Component, ...] = (
    PaxRecruitment(factor=pax, partner=ptip, available=promoter, occupied=occupied),
    # l01_tle4_pax2 holds the same free PAX2 on a TLE4 tetramer.
    RemodelerAccess(pool=pax).named("free_pax2_access"),
    ReceptorOutput(productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
                   available=occupied, message=message),
    tr.MessageDecay(message=message, inactive=inactive).named("avpr2_decay"),
    tr.Translation(message=message, free=tr.free, engaged=engaged, product=precursor).named("translate_avpr2"),
    SurfaceDelivery(precursor=precursor, surface=surface).named("pax2_surfacedelivery"),
    degradation(surface, 0.05 / T, source="Assume 20 T mean free receptor lifetime."),
    V2Exchange(ligand=avp, receptor=surface, bound=bound, assembled=vip.trimer,
               alpha=vip.active, beta_gamma=vip.partner, donor=vip.gtp, released=vip.gdp),
)
start: dict[Stock, Quantity] = {
    pax: 0 * U, ptip: 0 * U, promoter: 0.01 * U, occupied: 0 * U, message: 0 * U,
    inactive: 0 * U, engaged: 0 * U, precursor: 0 * U, surface: 0 * U, avp: 0 * U, bound: 0 * U,
}
