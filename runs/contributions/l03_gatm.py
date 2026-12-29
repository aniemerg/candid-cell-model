"""P50440 isoform 1 RHEA:13201. Intermembrane-facing GATM sites.

Prefer the primary purified human kidney dimer report PMID 3800397:
both apparent Km values 2.5 mM, conflicting with 2 and 3 micromolar
in the catalog. Assume 1 mM/U accessible amino acid, rapid exchange
through the outer membrane and rapid dimerization after import.
No hepatocyte half-life conversion. Optional coexpression of cytosolic
GAMT in the same cell avoids an assumption about interorgan transfer.
Cytosolic creatine feeds CKB or MCT12. Ornithine joins ARG1 output.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs.contributions import translation as tr
from runs.contributions.l05_shmt1 import glycine
from runs.contributions.l06_arg1 import arginine, ornithine
from runs.contributions.l07_kmt2a import sam, sah
from runs.contributions.l10_creatine import creatine
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class CreatineFormation(Component):
    source = (
        "Assume irreversible ping-pong kinetics for amidino transfer "
        "and a dilute GAMT reaction (EC 2.1.1.2) using nucleocytosolic "
        "SAM. Choose unit turnover per T at saturation for GATM and "
        "unit-input GAMT on the MCT12 timescale. The small denominator "
        "offset in U squared regularizes a jointly empty substrate pair."
    )
    gatm: Stock = reads_amount(U)
    gamt: Stock = reads_amount(U)
    arg: Stock = reads_amount(U)
    gly: Stock = reads_amount(U)
    orn: Stock = reads_amount(U)
    intermediate: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    turnover = parameter(1 / T, nonnegative=True)
    methylation = parameter(1 / (U * U * T), nonnegative=True)
    _den = arg * gly + 2.5 * U * (arg + gly) + 0.000001 * U * U
    transfer = cycle(
        rate=turnover * gatm * arg * gly / _den,
        per_cycle=[spend(1, arg), spend(1, gly), form(1, orn), form(1, intermediate)],
        publish_extent=True,
    )
    methylate = cycle(
        rate=methylation * gamt * intermediate * donor,
        per_cycle=[spend(1, intermediate), spend(1, donor), form(1, product), form(1, spent)],
        publish_extent=True,
    )


gatm = cell.stock(matrix, "ims_facing_gatm_sites", U)
gamt = cell.stock(cytosol, "active_gamt", U)
gaa = cell.stock(cytosol, "guanidinoacetate", U)
messages = tuple(cell.stock(cytosol, name + "_mrna", U) for name in ("gatm", "gamt"))
engaged = tuple(cell.stock(cytosol, name + "_ribosomes", U) for name in ("gatm", "gamt"))
formation = CreatineFormation(gatm=gatm, gamt=gamt, arg=arginine, gly=glycine, orn=ornithine,
                              intermediate=gaa, donor=sam, spent=sah, product=creatine)
parts: tuple[Component, ...] = (
    formation,
    *(tr.Translation(message=msg, free=tr.free, engaged=busy, product=enzyme).named("translate_" + name)
      for name, msg, busy, enzyme in zip(("gatm", "gamt"), messages, engaged, (gatm, gamt))),
    *(degradation(e, 0.05 / T, source="Assume 20 T site lifetime as for CKB-scale pulses.")
      for e in (gatm, gamt)),
)
start: dict[Stock, Quantity] = {x: 0 * U for x in (gatm, gamt, gaa, *messages, *engaged)}
