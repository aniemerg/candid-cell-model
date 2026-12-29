"""OPM-P01133-P00558. EGF is an upstream signal. PMID
26942675 and PMC4968903 identify ERK1/2 as the direct PGK1
Ser203 kinase, followed by PIN1-dependent exposure and TOM
recognition. Choose cytosolic ERK2 and a conditional PIN1 pulse
in this reported human cell context. Assume TIM23 and PAM
after TOM as for ATP5F1B. No presequence cleavage inferred.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, move, parameter, reads_amount
from runs.contributions import l03_p5cs as pam, l10_gapdh as glycolysis
from runs.contributions.l03_pgk1_pdk1 import pgk
from runs.contributions.l03_tom_transit import TomTransit, free
from runs.contributions.l09_turnover import Access
from runs.contributions.l10_dusp7 import active as erk, atp_c, adp_c
from runs.expression_inventory import cytosol, matrix
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation


class PgkExposure(Component):
    source = (
        "Borrow the ERK pathway 0.5/(U² T) transfer slope "
        "from l10_dusp7. Approximate PIN1 isomerization with "
        "rapid commitment to entry at 1/T at unit isomerase. "
        "Ignore reversal during capture. Buffer Mg and protons."
    )
    enzyme: Stock = reads_amount(U)
    isomerase: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    exposed: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    transfer = parameter(0.5 / (U * U * T), nonnegative=True)
    commitment = parameter(1 / (U * T), nonnegative=True)
    mark = cycle(rate=transfer * enzyme * plain * atp,
                 per_cycle=[move(1, plain, marked), move(1, atp, adp)], publish_extent=True)
    present = flow(source=marked, target=exposed, rate=commitment * isomerase * marked,
                   publish_total=True)


pin1 = cell.stock(cytosol, "active_pin1", U)
marked = cell.stock(cytosol, "pgk1_ps203", U)
exposed = cell.stock(cytosol, "tom_receptive_pgk1", U)
outer = cell.stock(cytosol, "tom_engaged_pgk1", U)
ims = cell.stock(matrix, "ims_pgk1", U)
held = cell.stock(matrix, "timm23_pam_pgk1", U)
bound = cell.stock(matrix, "hspa9_adp_pgk1", U)
parts: tuple[Component, ...] = (
    PgkExposure(enzyme=erk, isomerase=pin1, plain=glycolysis.pgk1, marked=marked,
                exposed=exposed, atp=atp_c, adp=adp_c),
    Access(pool=glycolysis.pgk1).named("pgk1_marking_access"),
    # Retain glycolytic capacity until committed. Equal activity assumed.
    glycolysis.GlycolyticPGK(enzyme=marked, donor=glycolysis.bpg, product=glycolysis.pg3,
                            adp=adp_c, atp=atp_c).named("pgk1_ps203_glycolysis"),
    degradation(marked, 0.05 / T, source="Assume 20 T marked lifetime."),
    Access(pool=marked).named("pgk1_ps203_access"),
    degradation(pin1, 0.05 / T, source="Finite isomerase pulse with ERK pathway lifetime."),
    TomTransit(pore=free, cargo=exposed, engaged=outer, delivered=ims).named("pgk1_tom"),
    pam.PamEntry(precursor=ims, free=pam.slots, held=held).named("pgk1_pam"),
    pam.MatrixMotor(held=held, free=pam.slots, motor=pam.motor, complexed=bound,
                    imported=pgk, atp=pam.atp_m, adp=pam.adp_m, pi=pam.phosphate).named("pgk1_motor"),
)
# With matched ERK and PDHK1 vary PIN1. Count PGK1 across both
# enzymes and every transit state, adjusting for supply and loss.
# One cytosolic ATP marks PGK1, one matrix ATP powers the motor.
start: dict[Stock, Quantity] = {s: 0 * U for s in (pin1, marked, exposed, outer, ims, held, bound)}
