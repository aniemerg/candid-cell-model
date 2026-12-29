"""RAR-beta2 activation requires more than receptor occupancy.

P19793 GO:0000977 and GO:0045944. Heterodimer-dependent regulation
(PMID 7935766) and RAR-beta2 promoter ChIP (PMC3278786) distinguish
unliganded binding from coactivator engagement. Supply a closed pulse
of preassembled RARalpha/RXRalpha. Assume ligand and SRC-1 permissive
for a fraction of bound receptors. Count one p300 per activated site
from the shared nuclear pool. No separate p300 catalysis is assigned.
Borrow promoter kinetics and background weight from l04_nkx28, with
cofactor exchange on the same 1 T scale at unit p300.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, proportional, reads_amount, share, spend
from runs import accessibility as ac
from runs.contributions import l04_mnt as mnt, l04_nkx28 as sites, l07_auts2 as p, transcription as tx
from runs.contributions.l09_turnover import Access
from runs.nuclear_inventory import cell, nucleus


class ReceptorBinding(sites.PromoterBinding):
    source = "P19793. One RAR-RXR per accessible response element."


class RetinoidResponse(Component):
    source = "PMC3278786. Assume p300 release precedes receptor departure."
    occupied: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    permissive = parameter(0.5, within=(0, 1))
    association = parameter(1 / (U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(occupied, capacity=ceiling * occupied, grant=proportional)
    recruit = cycle(
        rate=association * permissive * occupied * cofactor,
        per_cycle=[spend(1, occupied), spend(1, cofactor), form(1, active)],
    )
    reset = cycle(
        rate=release * active,
        per_cycle=[spend(1, active), form(1, occupied), form(1, cofactor)],
    )


class RARBTranscription(mnt.MNTTemplate):
    source = "PMC3278786. Model only the p300-positive induced share of RARB."


receptor = cell.stock(nucleus, "raralpha_rxralpha", U)
vacant = cell.stock(nucleus, "rarb2_vacant", U)
bound = cell.stock(nucleus, "rarb2_rar_rxr", U)
active = cell.stock(nucleus, "rarb2_rar_rxr_p300", U)
rna = cell.stock(nucleus, "rarb2_induced_rna", U)
parts: tuple[Component, ...] = (
    ReceptorBinding(free=receptor, vacant=vacant, bound=bound, opened=ac.opened, closed=ac.closed),
    # The RARB2 element here and the CEBPE RARE of l07_cebpe_rare both
    # draw the preassembled receptor, so its one policy sits here.
    Access(pool=receptor).named("raralpha_rxralpha_access"),
    RetinoidResponse(occupied=bound, cofactor=p.p300, active=active),
    RARBTranscription(
        productive=ac.productive, actb=tx.actb_available, aldh2=tx.aldh2_available,
        available=active, message=rna,
    ),
)
start: dict[Stock, Quantity] = {receptor: 0 * U, vacant: 0.001 * U, bound: 0 * U, active: 0 * U, rna: 0 * U}
