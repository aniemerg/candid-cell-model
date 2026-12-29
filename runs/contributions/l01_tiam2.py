"""PMID 15723051, PAR3-STEF coupling in neuronal polarity.
At fixed PAR and CDC42 inputs vary TIAM2 and compare PAK3 loading.
Count recruited TIAM2 as one retained PAR-associated CDC42-GTP
tracer, following l11_fgd5 scaffold excess. Each exchange releases
GDP and moves GTP to Rac1. Keep the existing Rac1 hydrolysis owner.
"""
from cellmodel import Component, Quantity, Stock, T, U
from runs.contributions.l11_fgd5 import bound
from runs.contributions.l12_dnmbp import TubaRecruitment
from runs.contributions.l12_kalrn import inactive, rac, gtp, gdp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class StefRecruitment(TubaRecruitment):
    source = (
        "Assume the PARD6G-containing complex can host STEF via PAR3 "
        "and full activity requires associated CDC42-GTP. Borrow Tuba "
        "1 T unit-input capture and 2 T residence with shared 2/T "
        "access. Match Kalirin exchange at unit Rac1-GDP and GTP."
    )


free = cell.stock(cytosol, "available_tiam2", U)
recruited = cell.stock(cytosol, "par_cdc42_gtp_tiam2", U)
parts: tuple[Component, ...] = (
    StefRecruitment(enzyme=free, scaffold=bound, recruited=recruited,
                    inactive=inactive, switched=rac, donor=gtp, displaced=gdp),
    synthesis(free, 0 * U / T, source="Optional neuronal STEF supply."),
    degradation(free, 0.1 / T, source="Borrow free Tuba 10 T lifetime."),
)
start: dict[Stock, Quantity] = {free: 0 * U, recruited: 0 * U}
