"""At fixed JAM sites compare PARD6G recruitment and LLGL2 marking
with an additional PARD6B-PRKCI cohort. Keep JAM attached while
this branch is occupied. Count one PAR3, JAM and kinase pair per
local assembly. The original LLGL2 owner resets the phosphate.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l01_pard3 import docked
from runs.contributions.l01_llgl2 import free, phospho_llgl2, atp_c, adp_c
from runs.contributions.l02_nrxn2 import TransContact
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class ParRecruitment(TransContact):
    source = (
        "R-HSA-419981 PMIDs 11447115 and 12953056 JAM/PAR3 recruitment. "
        "Select PARD6B with PRKCI. Assume 2/(U T) engagement as for "
        "PARD6G and 2 T dwell."
    )


class JunctionalTransfer(Component):
    source = (
        "PMC6561149 human LLGL2 with PKC iota supports the substrate. "
        "Assume junctional access and one effective linker transfer "
        "at 1/(U² T) as in l01_llgl2."
    )
    local: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    activity = parameter(1 / (U*U*T), nonnegative=True)
    mark = cycle(rate=activity * local * substrate * atp,
                 per_cycle=[move(1, substrate, product), move(1, atp, adp)], publish_extent=True)


partners = cell.stock(cytosol, "mobile_pard6b_prkci", U)
local = cell.stock(cytosol, "jam_pard3_pard6b_prkci", U)
parts: tuple[Component, ...] = (
    Access(pool=free).named("unmodified_llgl2_access"),
    Access(pool=partners).named("pard6b_prkci_access"),
    synthesis(partners, 0 * U/T, source="Optional supply of assembled PARD6B:PRKCI."),
    degradation(partners, 0.1/T, source="Assume 10 T mobile lifetime, five junctional dwell times."),
    ParRecruitment(receptor=docked, sites=partners, occupied=local, association=2 / (U*T)),
    JunctionalTransfer(local=local, substrate=free, product=phospho_llgl2, atp=atp_c, adp=adp_c),
)
start: dict[Stock, Quantity] = {partners: 0 * U, local: 0 * U}
