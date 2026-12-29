"""Optional prometaphase plus-end route after corona recruitment.

Compare SKA capture and unengaged KMN available for MAD1 signaling
with equal lattice input and different VASH2. No additional KMN,
polymer or corona assembled. The same site and KNL1 persist, one
dynactin returns per attachment as in l01_knl. Motor recruitment
for earlier corona assembly stays implicit in that baseline route.

UPB-Q02224-Q8NI77, PMID 19625775 (HeLa): KIF18A co-precipitates
with CENP-E in mitosis, and KIF18A depletion lowers CENP-E through
enhanced protein degradation, not transcription. So CENP-E loss
here slows as mitotic KIF18A of l01_kif18a rises, and KIF18A supply
changes congression through the motor teams that remain. Without
KIF18A the earlier 20 T lifetime is unchanged. The degradation route
and any bound complex are not resolved, and KIF18A is not consumed.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, cycle, external, flow, form, move, parameter, reads_amount
from cellmodel.expr import Parameter
from runs.contributions.l01_kif18a import held as kif18a_tip, motor as kif18a
from runs.contributions.l01_knl import kmn, attached
from runs.contributions.l10_exchange import atp_c, adp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l11_dynactin import dynactin
from runs.contributions.l12_vash2 import lattice, trimmed
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import Degradation, synthesis


class CenpeCongression(Component):
    source = (
        "Q02224 PMID 25908662, congression and single motor preference "
        "for detyrosinated tracks. Assume accessible spindle fraction "
        "represented by nascent lattice. Use relative productive weights "
        "1 and 0.5 with 1 U competing track midpoint. Dilute motors, no "
        "lattice depletion. Assume 1/T at unit KMN and saturating tracks "
        "and ATP per motor team, ATP half-scale 1 U. One ATP represents "
        "a productive step enabling attachment, a lower bound on transit "
        "cost. Lump subsequent capture and stripping. Water buffered."
    )
    motor: Stock = reads_amount(U)
    unengaged: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    scaffold: Stock = reads_amount(U)
    tyr: Stock = reads_amount(U)
    detyr: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    rate = parameter(1 / (U * T), nonnegative=True)
    _tracks = (detyr + 0.5 * tyr) / (1 * U + detyr + tyr)
    advance = cycle(rate=rate * motor * unengaged * _tracks * atp / (1 * U + atp),
                    per_cycle=[move(1, unengaged, engaged), form(1, scaffold),
                               move(1, atp, adp), form(1, pi)], publish_extent=True)


class GuardedLoss(Degradation):
    source = (
        "PMID 19625775. Keep the assumed 20 T lifetime without KIF18A. "
        "Assume loss falls toward one quarter of that rate as free plus "
        "tip-held KIF18A rises, half-effect at 1 U. The fourfold range "
        "and midpoint are assumed; only the direction is measured."
    )
    protein: Stock = reads_amount(U)
    guard: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    rate: Parameter = parameter(0.05 / T, nonnegative=True)
    floor = parameter(0.25, within=(0, 1))
    half = parameter(1 * U, within=(0.001, 1000))
    degrade: Flow = flow(
        source=protein, target=external("protein_fragments"),
        rate=rate * protein * (floor + (1 - floor) * half / (half + guard + held)),
        publish_total=True,
    )


motor = cell.stock(cytosol, "active_cenpe_teams", U)
parts: tuple[Component, ...] = (
    CenpeCongression(motor=motor, unengaged=kmn, engaged=attached, scaffold=dynactin,
                     tyr=lattice, detyr=trimmed, atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(motor, 0 * U / T, source="Optional prometaphase motor team availability."),
    GuardedLoss(protein=motor, guard=kif18a,
                held=kif18a_tip).named("degradation_" + motor.key.replace(".", "_")),
)
start: dict[Stock, Quantity] = {motor: 0 * U}
