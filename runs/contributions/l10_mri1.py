"""At matched MTAP input vary cytosolic MRI1 and compare ENOPH1
phosphate release and ADI1 formate supply. Retain one sulfur, six
carbons and one phosphate through isomerization and dehydration.
Assume forward salvage with downstream drainage and buffered water.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs import expression_sources
from runs.contributions.l02_enoph1 import precursor
from runs.contributions.l10_mtap import mtr1p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class MethylthioSalvage(Component):
    source = (
        "Q9BV20 RHEA:19989 PMID 19620624. Assume dilute MRI1 encounters. "
        "Human APIP dehydratase Km 9.32 micromolar (PMID 24367089), "
        "assumed 10 micromolar/U locally. Match ENOPH1 unit-scale "
        "activity without converting assay specific activity to T."
    )
    isomerase: Stock = reads_amount(U)
    dehydratase: Stock = reads_amount(U)
    aldose: Stock = reads_amount(U)
    ketose: Stock = reads_amount(U)
    diketo: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    maximum = parameter(1 / T, nonnegative=True)
    km = parameter(0.932 * U, within=(0.001, 1000))
    isomerize = cycle(rate=activity * isomerase * aldose,
                      per_cycle=[move(1, aldose, ketose)], publish_extent=True)
    dehydrate = cycle(rate=maximum * dehydratase * ketose / (km + ketose),
                      per_cycle=[move(1, ketose, diketo)], publish_extent=True)


active = cell.stock(cytosol, "active_mri1", U)
apip = cell.stock(cytosol, "active_apip", U)
ketose = cell.stock(cytosol, "methylthioribulose_1_phosphate", U)
route = MethylthioSalvage(isomerase=active, dehydratase=apip, aldose=mtr1p, ketose=ketose,
                          diketo=precursor).named("mri1_methylthiosalvage")
parts: tuple[Component, ...] = (
    route,
    *(part for enzyme in (active, apip) for part in (
        synthesis(enzyme, 0.1 * U / T, source="Assume balanced supply at 1 U."),
        degradation(enzyme, 0.1 / T, source="Borrow ENOPH1 mean lifetime 10 T."),
    )),
)
start: dict[Stock, Quantity] = {active: 1 * U, apip: 1 * U, ketose: 0 * U}


# MRI1 (UniProt Q9BV20, RHEA:19989) supplies the cytosol pool read by MethylthioSalvage.
# Assume effective cytosolic competence at chain release. Count each completed chain once
# after any delivery steps.
# Resolve a positive source through expression_sources.DETAILED. Keep the original loss.
expression_birth = expression_sources.replace_supply(
    parts, "MRI1", active, route="rapid", existing_message=True,
)
parts = expression_birth.parts
start.update(expression_birth.start)
