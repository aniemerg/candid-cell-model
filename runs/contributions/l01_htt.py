"""HTT-HAP1-supported anterograde transport of a mature BDNF pulse.

P42858. PMID 15242649 links huntingtin, HAP1 and dynactin p150
to BDNF vesicle transport. PMID 16339760 supports kinesin light
chain interaction with HAP1. Model only the outward leg in a
neuronal autocrine compartment. Supply one mature dimer per carrier
equivalent separately from newly translated BDNF. Do not seed its
mass again as precursor. No separate retrograde branch.

At fixed vesicles compare TrkB occupancy and GluA2 transport over
mobile HTT supply. Count one HTT, HAP1 and dynactin in assembled and
loaded, one kinesin in loaded. Count dimer in vesicle, loaded, distal,
extracellular and TrkB-bound states.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, proportional, reads_amount, share, spend
from runs.contributions.l01_syne4 import mobile
from runs.contributions.l05_bdnf_s6 import ligand
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynactin
from runs.contributions.l12_kif5c import ReceptorTransport
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class HttScaffold(Component):
    source = (
        "Assume one of each partner per functional set. Use 1 T "
        "assembly at unit inputs, 2 T residence and 2/T access. "
        "Assume release-competent distal vesicles and 1 T fusion delay."
    )
    htt: Stock = reads_amount(U)
    hap: Stock = reads_amount(U)
    dynactin: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    distal: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    limit = parameter(2 / T, nonnegative=True)
    access = share(assembled, capacity=limit * assembled, grant=proportional)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    fusion = parameter(1 / T, nonnegative=True)
    bind = cycle(rate=capture * htt * hap * dynactin,
                 per_cycle=[spend(1, htt), spend(1, hap), spend(1, dynactin), form(1, assembled)])
    release = cycle(rate=off * assembled,
                    per_cycle=[spend(1, assembled), form(1, htt), form(1, hap), form(1, dynactin)])
    secrete = flow(source=distal, target=ligand, rate=fusion * distal, publish_total=True)


class BDNFTransport(ReceptorTransport):
    source = (
        "Borrow GluA2 dispatch at 0.5/(U² T), 1 U track half-scale "
        "and one representative ATP turnover per trip. Return the "
        "assembled adaptor and kinesin intact before release."
    )


htt, hap, assembled, vesicle, loaded, distal = (
    cell.stock(cytosol, name, U) for name in (
        "mobile_htt", "mobile_hap1", "htt_hap1_dynactin", "mature_bdnf_vesicle",
        "kinesin_htt_hap1_dynactin_bdnf", "distal_bdnf_vesicle",
    )
)
parts: tuple[Component, ...] = (
    HttScaffold(htt=htt, hap=hap, dynactin=dynactin, assembled=assembled, distal=distal, ligand=ligand),
    BDNFTransport(cargo=vesicle, motor=mobile, adaptor=assembled, track=polymer, loaded=loaded,
                  arrived=distal, atp=atp_c, adp=adp_c, pi=phosphate_c),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (htt, hap, assembled, vesicle, loaded, distal)}
