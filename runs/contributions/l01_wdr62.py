"""CEP152-dependent WDR62 recruitment before CEP63.

PMID 26297806 finds a CDK5RAP2 → CEP152 → WDR62 → CEP63
localization hierarchy in human cells. Use available centrosomal
CDK5RAP2 as a permissive readout, mobile cytosolic WDR62 after
redistribution and sufficient CDK2. Exclude nuclear sequestration.

At fixed vacant sites and mobile CEP63 compare satellite retention,
parent completion and deuterosome access across WDR62 pulses. The
intermediate holds one parent, CEP152 and WDR62. Existing growth
returns CEP152 while the localized WDR62 stays through this pulse.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_cep152 import cep152, occupied
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_ccdc14 import mobile, vacant
from runs.contributions.l12_lrrk1 import scaffold
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class ParentRecruitment(Component):
    source = (
        "Assume rapid CEP152 targeting followed by WDR62 capture "
        "in one committed step. Borrow CEP72 positioning and CCDC14 "
        "targeting 1 T times at unit input. Effective 1:1 sites."
    )
    available: Stock = reads_amount(U)
    cdk5rap2: Stock = reads_amount(U)
    recruiter: Stock = reads_amount(U)
    wdr: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    cep63: Stock = reads_amount(U)
    growing: Stock = reads_amount(U)
    retained: Stock = reads_amount(U)
    recruitment = parameter(1 / (U * U * U * T), nonnegative=True)
    localization = parameter(1 / (U * T), nonnegative=True)
    position = cycle(rate=recruitment * available * cdk5rap2 * recruiter * wdr,
                     per_cycle=[move(1, available, intermediate), spend(1, recruiter), spend(1, wdr)])
    finish = cycle(rate=localization * intermediate * cep63,
                   per_cycle=[move(1, intermediate, growing), spend(1, cep63), form(1, retained)],
                   publish_extent=True)


free = cell.stock(cytosol, "mobile_wdr62", U)
poised = cell.stock(cytosol, "parent_cep152_wdr62", U)
retained = cell.stock(cytosol, "parent_retained_wdr62", U)
parts: tuple[Component, ...] = (
    ParentRecruitment(available=vacant, cdk5rap2=scaffold, recruiter=cep152, wdr=free,
                      intermediate=poised, cep63=mobile, growing=occupied, retained=retained),
    Access(pool=vacant).named("vacant_parent_cep152_access"),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (free, poised, retained)}
