"""Human-GEM MAR04421. At matched ENO1 supply and dADP from RNR,
more PKM1 can feed RRM1 feedback without NDP kinase ATP expenditure.
Count one pyruvate per transfer to either nucleotide and conserve
each adenylate family separately. MAR06627 adds dTDP competition
with NME4 and ATP-dependent NDPK. At low PEP, dTTP and pyruvate
can instead restore dTDP, competing with ASMTL for dTTP. Use an optional muscle cohort,
distinct from the existing PKLR activity in l10_pyruvate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_dctd import dtdp, dttp
from runs.contributions.l09_turnover import Access
from runs.contributions.l02_glycan import udp
from runs.contributions.l06_tpk1 import utp
from runs.contributions.l02_rrm1 import datp
from runs.contributions.l05_txnrd1 import dadp
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_srd5a3 import cdp
from runs.contributions.l12_sgpl1 import ctp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_pyruvate import pep, pyruvate
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MusclePepTransfer(Component):
    source = (
        "P14618 RHEA:30729. Rabbit muscle dADP use (P1506 product "
        "information, Sigma) and PKM1 ADP preference (Israelsen and "
        "Vander Heiden, Semin Cell Dev Biol 2015). Assume tenfold "
        "weaker dADP binding, common 1 U ADP and PEP scales and 1/T "
        "per competent site. Buffer Mg, K and protons. "
        "EMT 43 (2008) 455-459 supports dTDP transfer in vitro. "
        "Borrow reverse direction from rabbit muscle ATP reaction "
        "(PMID 164465). Assume same dNDP weights and 0.001 reverse "
        "weight for strong forward bias, unmeasured for human dTTP."
    )
    # MAR04171 RHEA:30297. PMC4662905 ref 40 gives ADP > GDP > dADP
    # affinity. Assume GDP weight 0.3, intermediate on a log scale.
    # At fixed PEP, GDP diverts ATP production toward GTP for UCK2.
    sites: Stock = reads_amount(U)
    pep: Stock = reads_amount(U)
    pyruvate: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    dadp: Stock = reads_amount(U)
    datp: Stock = reads_amount(U)
    dtdp: Stock = reads_amount(U)
    dttp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    # MAR04193 RHEA:56954. PMC4662905 ref 40 places CDP below dADP.
    # Assume one further threefold decrease. CMPK1 can now supply CDP
    # for CTP regeneration and PCYT2 use, at one PEP cost.
    cdp: Stock = reads_amount(U)
    ctp: Stock = reads_amount(U)
    # MAR04210 RHEA:56950. PMC4662905 ref 40 places UDP between GDP
    # and dADP. Interpolate a weight 0.15. Return free UTP to PFKM,
    # keeping the reserved glycan UTP pool separate.
    udp: Stock = reads_amount(U)
    utp: Stock = reads_amount(U)
    uracil = parameter(0.15, nonnegative=True)
    cytosine = parameter(0.033, nonnegative=True)
    guanine = parameter(0.3, nonnegative=True)
    maximum = parameter(1 / T, nonnegative=True)
    relative = parameter(0.1, nonnegative=True)
    reverse = parameter(0.001, nonnegative=True)
    _ribo = adp + cytosine * cdp + guanine * gdp + uracil * udp
    _binding = _ribo + relative * (dadp + dtdp + reverse * dttp)
    _common = maximum * sites / (1 * U + pep + reverse * pyruvate) / (1 * U + _binding)
    _rate = _common * pep
    ribo = cycle(rate=_rate * adp, per_cycle=[move(1, pep, pyruvate), move(1, adp, atp)],
                 publish_extent=True)
    deoxy = cycle(rate=_rate * relative * dadp,
                  per_cycle=[move(1, pep, pyruvate), move(1, dadp, datp)], publish_extent=True)
    charge_gdp = cycle(rate=_rate * guanine * gdp,
                       per_cycle=[move(1, pep, pyruvate), move(1, gdp, gtp)], publish_extent=True)
    charge_cdp = cycle(rate=_rate * cytosine * cdp,
                       per_cycle=[move(1, pep, pyruvate), move(1, cdp, ctp)], publish_extent=True)
    charge_udp = cycle(rate=_rate * uracil * udp,
                       per_cycle=[move(1, pep, pyruvate), move(1, udp, utp)], publish_extent=True)
    thymidine = cycle(rate=_rate * relative * dtdp,
                      per_cycle=[move(1, pep, pyruvate), move(1, dtdp, dttp)], publish_extent=True)
    restore = cycle(rate=_common * reverse * pyruvate * relative * dttp,
                    per_cycle=[move(1, pyruvate, pep), move(1, dttp, dtdp)], publish_extent=True)


active = cell.stock(cytosol, "active_pkm1_sites", U)
route = MusclePepTransfer(sites=active, pep=pep, pyruvate=pyruvate, adp=adp_c,
                          atp=atp_c, dadp=dadp, datp=datp, dtdp=dtdp, dttp=dttp,
                          gdp=gdp, gtp=gtp, cdp=cdp, ctp=ctp, udp=udp, utp=utp)
parts: tuple[Component, ...] = (
    route, Access(pool=dttp).named("dttp_access"),
    synthesis(active, 0 * U / T, source="Optional PKM1 tetramer site pulse."),
    degradation(active, 0.05 / T, source="Borrow muscle PGAM2 illustrative 20 T lifetime."),
)
start: dict[Stock, Quantity] = {active: 0 * U}
