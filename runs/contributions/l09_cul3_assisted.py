"""R-HSA-8952630, R-HSA-8952631, PMID 18805092. Select Ac-UBE2M:DCUN1D2 and
the KBTBD6/KBTBD7 heterodimer (PMID 25684205). Start with matched
CUL3-RBX1 arms already carrying one NEDD8 between them. Resolve
the remaining single transfer. The binding input and transfer
product include COMMDs:CCDC22 despite the intervening shorthand.
Retain one CCC from initial contact until final release. No basal CRL3
supply changes. Compare TIAM1 tagging and CCC availability for
Commander. Count paired arms in every stage and both marks after
transfer, including in GABARAP-bound assemblies.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l09_commd1 import ccc
from runs.contributions.l09_dcun1d2 import bound, factor, free
from runs.contributions.l09_kbtbd7 import pair, active
from runs.contributions.l09_turnover import Access
from runs.contributions.l12_tgfb1i1 import InhibitorBinding
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class KbtbdActivation(Component):
    source = (
        "Assume stable adaptor recruitment on partially modified "
        "scaffold. Match assisted CRL1 unit-input encounters and 2 T "
        "post-transfer residence. Return discharged E2 before DCUN1D2."
    )
    core: Stock = reads_amount(U)
    adaptor: Stock = reads_amount(U)
    ligase: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    support: Stock = reads_amount(U)
    idle: Stock = reads_amount(U)
    modified: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    on = parameter(1 / (U * T), nonnegative=True)
    transfer = parameter(1 / T, nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    assemble = cycle(rate=on * core * adaptor,
                     per_cycle=[move(1, core, ligase), spend(1, adaptor)])
    activate = cycle(rate=transfer * docked,
                     per_cycle=[move(1, docked, modified), form(1, idle)],
                     publish_extent=True)
    release = cycle(rate=off * modified,
                    per_cycle=[move(1, modified, complete), form(1, cofactor), form(1, support)])


class CccRecruitment(InhibitorBinding):
    source = (
        "Assume 1/(U T) association and 0.5/T off during CCC and "
        "positioned donor recruitment, matching the CRL1 relay. "
        "Transfer now first order 1/T at occupied sites."
    )


tethered = cell.stock(cytosol, "ccc_kbtbd67_one_nedd8", U)
core, ligase, docked, modified = states = tuple(cell.stock(cytosol, name, U) for name in (
    "paired_cul3_one_nedd8", "kbtbd67_cul3_one_nedd8", "kbtbd67_dcun1d2_loaded",
    "kbtbd67_dcun1d2_ccc_activated",
))

parts: tuple[Component, ...] = (
    CccRecruitment(inhibitor=ccc, partner=ligase, bound=tethered).named("dock_kbtbd67_ccc"),
    Access(pool=tethered).named("ccc_kbtbd67_access"),
    CccRecruitment(inhibitor=bound, partner=tethered, bound=docked).named("dock_kbtbd67_ube2m"),
    Access(pool=docked).named("kbtbd67_docked_access"),
    KbtbdActivation(core=core, adaptor=pair, ligase=ligase, docked=docked, support=ccc,
                    idle=free, modified=modified, cofactor=factor, complete=active),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (*states, tethered)}
