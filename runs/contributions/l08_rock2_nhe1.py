"""OPM-O75116-P19634. PMID 25578862 assigns direct Thr653
transfer to ROCK I and II and partial transport responses to
Thr653 and Ser703 in fibroblasts. Select the ROCK2 arm on free
surface sites only. Follow the alternate single-mark convention
of l08_rsk_nhe1. Omit joint marking and reset in this short pulse.

At fixed RSK supply compare YWHAZ recruitment and sodium pump
demand with changing RhoA-GTP. One ATP to ADP per Thr653 mark.
Count NHE1 across free, Ser648, Ser703, protected, Thr653 and
retired cohorts. All states retain one Na per H exchange.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions import l08_nhe1 as nhe, l12_rock2 as rock
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class ThrMark(Component):
    source = (
        "Adopt ROCK2 RhoA-GTP occupancy midpoint 1 U and dilute client "
        "1/(U² T) transfer as in l01_crmp2. Assume no ligand depletion "
        "and sparse competing clients. Buffer Mg and protons."
    )
    kinase: Stock = reads_amount(U)
    rho: Stock = reads_amount(U)
    free: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    mark = cycle(
        rate=transfer * kinase * rho / (1 * U + rho) * free * donor,
        per_cycle=[move(1, free, marked), move(1, donor, spent)], publish_extent=True,
    )


class ThrExchange(nhe.SurfaceExchange):
    source = (
        "Assume half of the illustrative Ser703-bound gain at fixed "
        "reversal. Exchange still responds symmetrically to the gradient."
    )
    gain = parameter(1.5, nonnegative=True)
    _boost = gain * nhe.SurfaceExchange._rate
    entry = cycle(
        rate=_boost * nhe.SurfaceExchange.no * nhe.SurfaceExchange.hi,
        per_cycle=[move(1, nhe.SurfaceExchange.no, nhe.SurfaceExchange.ni),
                   move(1, nhe.SurfaceExchange.hi, nhe.SurfaceExchange.ho)], publish_extent=True,
    )
    reverse = cycle(
        rate=_boost * nhe.SurfaceExchange.ni * nhe.SurfaceExchange.ho,
        per_cycle=[move(1, nhe.SurfaceExchange.ni, nhe.SurfaceExchange.no),
                   move(1, nhe.SurfaceExchange.ho, nhe.SurfaceExchange.hi)], publish_extent=True,
    )


marked = cell.stock(cytosol, "surface_nhe1_pthr653", U)
parts: tuple[Component, ...] = (
    ThrMark(kinase=rock.kinase, rho=rock.signal, free=nhe.active, marked=marked,
            donor=nhe.atp_c, spent=nhe.adp_c),
    ThrExchange(carrier=marked, ni=nhe.sodium_in, no=nhe.sodium_out, hi=nhe.h_in, ho=nhe.h_out),
    degradation(marked, 0.1 / T, source="Same 10 T residence as free NHE1."),
)
start: dict[Stock, Quantity] = {marked: 0 * U}
