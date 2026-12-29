"""Reactome R-HSA-1454843. Resolve the MMP7 alternative in airway repair.

Compare recovered JUP available for precursor loading and nuclear entry
at matched surface cargo with and without active matrilysin. Add both
catenin-specific CTF1 pools to soluble CTF2 for the ectodomain balance.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions.l06_ank3 import pair
from runs.contributions.l06_procdh1 import alternative, gamma
from runs.contributions.l09_aph1a import enzyme
from runs.contributions.l12_cdh1_cleavage import shed, stub, residual, soluble
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis, degradation


class RepairShedding(Component):
    source = (
        "PMC1868120, airway repair and epithelial cell evidence for "
        "MMP7-dependent shedding with ~38 kDa membrane fragment. "
        "Assume equal accessibility of the extracellular domain on both "
        "mature catenin forms and dilute substrate. Borrow ADAM10 activity "
        "and buffer water. No MMP3 or plasmin activity inferred here."
    )
    protease: Stock = reads_amount(U)
    intact: Stock = reads_amount(U)
    ectodomain: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut = cycle(rate=activity * protease * intact,
                per_cycle=[spend(1, intact), form(1, ectodomain), form(1, remnant)],
                publish_extent=True)


class PlakoglobinRelease(Component):
    source = (
        "PMID 11953314, PS1 processing of metalloprotease remnants. "
        "Extrapolate the CTNNB1 pathway to the identical CDH1 substrate "
        "carrying JUP, assuming rapid dissociation after cleavage and "
        "the same unit hazard at 1 U secretase."
    )
    secretase: Stock = reads_amount(U)
    remnant: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    membrane: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    release = cycle(rate=activity * secretase * remnant,
                    per_cycle=[spend(1, remnant), form(1, partner),
                               form(1, membrane), form(1, tail)], publish_extent=True)


# Index pericellular enzyme at the same surface boundary as the shared ectodomain.
active = cell.stock(cytosol, "pericellular_active_mmp7", U)
retained = cell.stock(cytosol, "surface_cdh1_ctf1_jup", U)
parts: tuple[Component, ...] = (
    RepairShedding(protease=active, intact=pair, ectodomain=shed, remnant=stub).named("mmp7_beta"),
    RepairShedding(protease=active, intact=alternative, ectodomain=shed, remnant=retained).named("mmp7_jup"),
    PlakoglobinRelease(secretase=enzyme, remnant=retained, partner=gamma, membrane=residual, tail=soluble),
    synthesis(active, 0 * U / T, source="Optional local secretion and maturation during repair."),
    degradation(active, 0.05 / T, source="Assume effective loss on the ADAM10 20 T timescale."),
)
start: dict[Stock, Quantity] = {active: 0 * U, retained: 0 * U}
