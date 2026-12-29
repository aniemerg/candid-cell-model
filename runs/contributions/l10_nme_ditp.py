"""MAR07881. Compare mobile NDPK for DAB2 pits and ATP recovery
at matched dITP as nuclear entry varies. Assume rapid nucleotide
exchange through pores as in l10_nuclear_dtymk. Count dIDP + dITP
+ dIMP and ATP + ADP separately. Each hydrolysis releases one PPi.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l01_dctd import dtdp, dttp, dctp
from runs.contributions.l10_cmpk1 import dcdp
from runs.contributions.l02_glycan import kinase
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_itpa import active, ppi, itp
from runs.contributions.l10_srd5a3 import cdp, ctp
from runs.contributions.l10_nuclear_dtymk import DtymkPartition
from runs.contributions.l10_pyruvate import dgdp, dgtp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus
from runs.contributions.l10_itpa import dimp
from runs.contributions.l10_itpa import ditp


class NmePartition(DtymkPartition):
    source = (
        "P15531/P22392 nuclear activity per MAR07881. As for pit NME1, "
        "draw from mobile NDPK, with turnover outside nucleus. Assume "
        "1 T residence like DTYMK, entry conditional on nuclear scenario."
    )


class DeoxyInosineHydrolysis(Component):
    source = (
        "PMID 11278832 human ITPA dITP Km 0.31 mM at local 0.1 mM/U. "
        "Borrow ribo-ITP 1/T turnover and assume competitive inhibition "
        "by ITP at its 0.51 mM Km. Intended for an isolated dITP pulse "
        "since reciprocal competition on ribo-ITP is omitted. Water buffered."
    )
    enzyme: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    released: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    recover = cycle(rate=turnover * enzyme * substrate /
                    (3.1 * U * (1 + competitor / (5.1 * U)) + substrate),
                    per_cycle=[move(1, substrate, product), form(1, released)], publish_extent=True)


class NuclearNmeExchange(Component):
    source = (
        "MAR07881 and MAR07885. Assume shared nuclear NME1/2 occupancy, "
        "1 U binding scales, 1/T turnover and unit exchange ratios as "
        "in l10_ndpk_dt. Mg buffered. Compare CTP available to DOLK at "
        "fixed CDP input with and without dIDP competition. Each paired "
        "transfer conserves CDP+CTP and ATP+ADP."
    )
    sites: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    it: Stock = reads_amount(U)
    idp: Stock = reads_amount(U)
    ct: Stock = reads_amount(U)
    cd: Stock = reads_amount(U)
    td: Stock = reads_amount(U)
    tt: Stock = reads_amount(U)
    gd: Stock = reads_amount(U)
    gt: Stock = reads_amount(U)
    dcd: Stock = reads_amount(U)
    dct: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    _bound = atp + adp + it + idp + ct + cd + td + tt + gd + gt + dcd + dct
    _rate = turnover * sites / (1 * U + _bound) / (1 * U)
    # MAR07891. Compare dCTP access by DCTPP1 during a GUK1 pulse.
    # Keep deoxycytidine and ribocytidine pools separately balanced.
    charge_dc = cycle(rate=_rate * atp * dcd,
                      per_cycle=[move(1, atp, adp), move(1, dcd, dct)], publish_extent=True)
    return_dc = cycle(rate=_rate * adp * dct,
                      per_cycle=[move(1, adp, atp), move(1, dct, dcd)], publish_extent=True)
    # MAR07888. PKLR and nuclear NME compete for GUK1 product.
    # Count dGDP + dGTP through both directions, excluding matrix stocks.
    charge_g = cycle(rate=_rate * atp * gd,
                     per_cycle=[move(1, atp, adp), move(1, gd, gt)], publish_extent=True)
    return_g = cycle(rate=_rate * adp * gt,
                     per_cycle=[move(1, adp, atp), move(1, gt, gd)], publish_extent=True)
    charge_i = cycle(rate=_rate * atp * idp,
                     per_cycle=[move(1, atp, adp), move(1, idp, it)], publish_extent=True)
    return_i = cycle(rate=_rate * adp * it,
                     per_cycle=[move(1, adp, atp), move(1, it, idp)], publish_extent=True)
    charge_c = cycle(rate=_rate * atp * cd,
                     per_cycle=[move(1, atp, adp), move(1, cd, ct)], publish_extent=True)
    return_c = cycle(rate=_rate * adp * ct,
                     per_cycle=[move(1, adp, atp), move(1, ct, cd)], publish_extent=True)
    # MAR07887 RHEA:27685. At equal DTYMK input compare dTTP available
    # to RRM1 with and without CDP occupancy. Preserve dTDP + dTTP.
    charge_t = cycle(rate=_rate * atp * td,
                     per_cycle=[move(1, atp, adp), move(1, td, tt)], publish_extent=True)
    return_t = cycle(rate=_rate * adp * tt,
                     per_cycle=[move(1, adp, atp), move(1, tt, td)], publish_extent=True)


local = cell.stock(nucleus, "active_nme_ndpk", U)
(didp,) = (cell.stock(cytosol, name, U) for name in ("didp",))
partition = NmePartition(free=kinase, local=local)
route = NuclearNmeExchange(sites=local, atp=atp_c, adp=adp_c, idp=didp, it=ditp,
                           ct=ctp, cd=cdp, td=dtdp, tt=dttp, gd=dgdp, gt=dgtp,
                           dcd=dcdp, dct=dctp)
# dIDP is now contested: the NME exchange above phosphorylates it toward
# dITP and the NUDT16 branch in l05b_nudt16_didp (R-HSA-2509793) cuts it
# to dIMP instead. The pool therefore needs the one share policy it
# lacked, declared here with the stock.
parts: tuple[Component, ...] = (
    partition, route, Access(pool=ditp).named("ditp_access"),
    Access(pool=didp).named("didp_access"),
    DeoxyInosineHydrolysis(enzyme=active, substrate=ditp, competitor=itp, product=dimp, released=ppi),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (local, didp)}
