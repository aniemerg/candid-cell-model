"""Beta-cell partition of EARP between TFRC and granule maturation.

At matched TGN-proximal mature insulin vary EIPR1 and compare Rab27A
granule transport and transferrin return. Include localized EARP in
all four subunit totals. Each proximal unit carries one mature insulin
equivalent. No direct contact of a cytosolic tether with luminal insulin.
"""
from cellmodel import Component, Quantity, Stock, T, U, flow, parameter, reads_amount
from runs.contributions.l01_ins_granule import cargo
from runs.contributions.l01_ska2 import SkaPairing
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_vps52 import earp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GranuleRecruitment(SkaPairing):
    source = (
        "Q53HC9 PMID 31721635 insulin-secreting cells, EIPR1 supports "
        "EARP membrane localization and mature cargo retention. Select "
        "EARP over GARP. Assume one EIPR1 site per tetramer, 1/(U T) "
        "recruitment and 0.5/T redistribution, stable subunit totals."
    )


class CargoRetention(Component):
    source = (
        "Approximate escape from TGN-proximal accumulation by successful "
        "retention through granule maturation. Use 1 T unit EARP scale "
        "as for TFRC capture and assume processing complete on input. "
        "Apply to the extra cohort only, before MYRIP transport."
    )
    tether: Stock = reads_amount(U)
    proximal: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    maturation = parameter(1 / (U * T), nonnegative=True)
    deliver = flow(source=proximal, target=retained, rate=maturation * tether * proximal, publish_total=True)


free, local, proximal = states = tuple(cell.stock(cytosol, name, U) for name in (
    "available_eipr1", "granule_eipr1_earp", "tgn_proximal_mature_insulin"))
parts: tuple[Component, ...] = (
    Access(pool=earp).named("earp_cargo_choice"),
    GranuleRecruitment(first=free, second=earp, pair=local).named("eipr1_granulerecruitment"),
    CargoRetention(tether=local, proximal=proximal, retained=cargo),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
