"""R-HSA-5689630, BAP1 binds its interacting complex. This cell had the
PR-DUB cores only preassembled: l09_asxl2 supplies an active BAP1-ASXL2
complex as an optional cohort and says so, l07_mbd6 supplies another,
and ASXL3 appears in l04_asxl3 only in its thyroid-receptor role. So
BAP1 itself was never a pool and could not be limiting. This makes it
one and assembles two cores from it.

The free partner that becomes limiting is BAP1: one pool feeds both the
ASXL2 core and an ASXL3 core, and PMID 26416890, cited in l09_asxl2,
has those cores mutually exclusive, which is what a shared subunit
gives. The competing reactions that see it: each core's own
H2AK119ub deubiquitination, which returns free H2A to PRC1 and
ubiquitin to UBE2E1 charging, and the HCF-1 editing that draws on a
BAP1 complex in l09_bap1_hcf. ASXL3 is contested too, since the
thyroid-receptor repression of l04_asxl3 takes the same free pool, so
more PR-DUB means less repression at the positive TRE and the other
way round.

Both free subunits are supplied at zero by default, so the existing
preassembled comparisons are unchanged until a cohort is supplied.
Implemented and parse-checked only. Not exercised in a run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l09_turnover import shared_draws
from runs.contributions.l04_asxl3 import free as asxl3
from runs.contributions.l09_asxl2 import AsxlTwoCapture, AsxlTwoRelease, active as core_two
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_ube2e1 import ubiquitin
from runs.nuclear_inventory import cell, h2a, h2aub, nucleus
from runs.protein_turnover import degradation, synthesis


class CoreAssembly(Component):
    source = (
        "R-HSA-5689630 with ASXL2 among the complex members, and "
        "PMID 20805357, its reference, as recalled and not re-read "
        "here: BAP1 is found in a complex with ASXL proteins and host "
        "cell factor. No association rate is reported. Borrowed: the "
        "1/(U T) capture this cell uses for nuclear scaffold contacts, "
        "including the ASXL3-LSD1 one. Assumed: one BAP1 per ASXL "
        "subunit, a stable core once formed, so no dissociation is "
        "written, and the remaining members of the complex are "
        "permissive and untracked, as the preassembled cohorts assume."
    )
    enzyme: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    core: Stock = reads_amount(U)
    association = parameter(1 / (U * T), nonnegative=True)
    assemble = cycle(rate=association * enzyme * subunit,
                     per_cycle=[spend(1, enzyme), spend(1, subunit), form(1, core)],
                     publish_extent=True)


class AsxlThreeCapture(AsxlTwoCapture):
    source = (
        "Assume the ASXL3 core reads H2AK119ub exactly as the ASXL2 "
        "core does, at the same 0.3/(U T) capture and 0.5/T escape. "
        "No measurement separates the two cores' activity here."
    )


class AsxlThreeRelease(AsxlTwoRelease):
    source = "Borrow the same 1/T cleavage and intact enzyme as the ASXL2 core."


# Owned here: free BAP1, free ASXL2 and the ASXL3 core with its bound
# mark. The ASXL2 core keeps its owner (l09_asxl2) with its policies,
# free ASXL3 keeps l04_asxl3 where its policy is added with this change,
# and the H2A and ubiquitin pools keep theirs.
bap1 = cell.stock(nucleus, "available_bap1", U)
asxl2 = cell.stock(nucleus, "available_asxl2", U)
core_three = cell.stock(nucleus, "active_bap1_asxl3", U)
held = cell.stock(nucleus, "bap1_asxl3_h2ak119ub", U)
parts: tuple[Component, ...] = (
    CoreAssembly(enzyme=bap1, subunit=asxl2, core=core_two).named("l06_bap1_asxl2_assembly"),
    CoreAssembly(enzyme=bap1, subunit=asxl3, core=core_three).named("l06_bap1_asxl3_assembly"),
    AsxlThreeCapture(inhibitor=core_three, partner=h2aub, bound=held,
                     association=0.3 / (U * T)).named("l06_bap1_asxl3_capture"),
    AsxlThreeRelease(occupied=held, enzyme=core_three, site=h2a,
                     returned=ubiquitin).named("l06_bap1_asxl3_release"),
    Access(pool=bap1).named("l06_available_bap1_access"),
    Access(pool=core_three).named("l06_bap1_asxl3_access"),
    Access(pool=held).named("l06_bap1_asxl3_h2a_access"),
    synthesis(bap1, 0 * U / T, source="Optional free BAP1 cohort. The cores are otherwise preassembled."),
    degradation(bap1, 0.05 / T, source="Borrow the 20 T lifetime of the ASXL1-associated complex."),
    synthesis(asxl2, 0 * U / T, source="Optional free ASXL2 cohort."),
    degradation(asxl2, 0.05 / T, source="Assume the same 20 T lifetime while unpaired."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (bap1, asxl2, core_three, held)}

parts = (*parts, *shared_draws(asxl2))
