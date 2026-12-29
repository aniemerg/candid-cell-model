"""PMID 16049014. MC3T3 reporter responses implicate ActRIIA
and BMPRII, COS7 assays support ALK3 and ALK6. Select one plausible
human ALK3/ActRIIA combination. Neither exclusive pairing nor direct
affinity follows from reporter activity. Supply mature GDF7 dimers.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_bmp4_acvr2a import BmpAssembly, RemodelerAccess, free, two, atp_c, adp_c
from runs.contributions.l02_crim1 import smad1, smad1_p
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class GdfSevenAssembly(BmpAssembly):
    source = "Transfer BMP2 type I first order, dwell and two effective ATP priming marks to GDF7."


class GdfSevenSignal(Component):
    source = (
        "Borrow BMP4 unit signal at 1 U inputs. Retain ligand and "
        "receptor tetramer for this pulse. Collapse two SMAD1 marks."
    )
    receptor: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    signal = cycle(rate=activity * receptor * substrate * donor,
                   per_cycle=[move(1, substrate, product), move(2, donor, spent)], publish_extent=True)


ligand, single, double, poised, active = states = tuple(
    cell.stock(cytosol, "gdf7_" + name, U)
    for name in ("external", "one_alk3", "two_alk3", "alk3_actriia", "primed_alk3_actriia")
)
parts: tuple[Component, ...] = (
    GdfSevenAssembly(ligand=ligand, chain=free, second=two, single=single, double=double,
                     poised=poised, active=active, donor=atp_c, spent=adp_c),
    *(RemodelerAccess(pool=s).named(f"gdf7_access_{i}") for i, s in enumerate((single, double, poised))),
    GdfSevenSignal(receptor=active, substrate=smad1, product=smad1_p, donor=atp_c, spent=adp_c),
)
# Compare BMP4 assembly at equal ALK3 and varied GDF7. Each state
# retains one dimer and both final states retain one ActRIIA pair.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
