"""R-HSA-2176416 and R-HSA-2176417. PMID 15496141 used
recombinant human NEDD4L and mouse Smad7. Select the cytosolic
receptor destination after nuclear association. Compare SERPINE1
occupancy and ULK1 tagging with varied nuclear NEDD4L entry.
Count all complexes in SMAD7 and NEDD4L until release, then
retain SMAD7 and receptor together as in R-HSA-2169050.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, parameter, reads_amount, spend
from runs.contributions.l07_smad7_pai import local, smad7
from runs.contributions.l09_nedd4l import ligase
from runs.contributions.l09_smurf1_smad7 import DualSmurfTransfer, SmurfRecruitment, dual, charged, e2
from runs.contributions.l09_spop import CoreExchange
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_tgfbr1 import active
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell, nucleus


class NeddTraffic(CoreExchange):
    source = (
        "Assume a mobile free ligase fraction with optional entry "
        "(compare 0.5/T to match SMAD7) and 1/T return. Existing "
        "cytosolic synthesis and loss only. Transport work implicit."
    )


class BoundNeddExport(Component):
    source = (
        "Assume 1/T export, twice free SMAD7 export. Permit escape "
        "in cytosol at 0.5/T before receptor docking."
    )
    bound: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    ligand: Stock = reads_amount(U)
    inhibitor: Stock = reads_amount(U)
    transit = parameter(1 / T, nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    export = flow(source=bound, target=returned, rate=transit * bound, publish_total=True)
    release = cycle(rate=escape * returned,
                    per_cycle=[spend(1, returned), form(1, ligand), form(1, inhibitor)])


nuclear = cell.stock(nucleus, "nuclear_nedd4l", U)
bound = cell.stock(nucleus, "nedd4l_smad7", U)
returned, held, first, single, second = states = tuple(cell.stock(cytosol, name, U) for name in (
    "nedd4l_smad7", "nedd4l_smad7_tgfbr1", "ub_nedd4l_smad7_tgfbr1",
    "nedd4l_ub_smad7_tgfbr1", "ub_nedd4l_ub_smad7_tgfbr1",
))
parts: tuple[Component, ...] = (
    NeddTraffic(cyt=ligase, nuc=nuclear, entry=0 / T),
    SmurfRecruitment(inhibitor=local, partner=nuclear, bound=bound).named("nedd4l_bind_smad7"),
    BoundNeddExport(bound=bound, returned=returned, ligand=ligase, inhibitor=smad7),
    SmurfRecruitment(inhibitor=returned, partner=active, bound=held).named("nedd4l_dock_tgfbr1"),
    DualSmurfTransfer(held=held, donor=charged, spent=e2, first=first, single=single,
                      second=second, dual=dual, ligase=ligase).named("nedd4l_tag_tgfbr1_smad7"),
    *(Access(pool=s).named("nedd4l_smad7_" + name + "_access") for s, name in (
        (nuclear, "free"), (bound, "bound"), (returned, "returned"), (held, "held"),
        # The dual-tagged complex is now drawn by both fates in
        # l09b_tgfbr_degradation (proteasomal destruction and chain removal),
        # so its one shared policy belongs here with the declaration.
        (second, "dual_tagged"),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (nuclear, bound, *states)}
