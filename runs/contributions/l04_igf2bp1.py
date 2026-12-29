"""Reversible translational masking on the existing ACTB templates.

R-HSA-428296 and doi:10.1038/nature04115 support IGF2BP1/ZBP1
association with beta-actin RNA and repression during transport.
Transfer the direction to a human localization pulse. Pool spatial
arrival and Src-dependent dissociation in a single release rate.
Count one functional binding unit per occupied message, leaving
oligomerization unresolved. Do not alter already committed ribosomes.

At matched ACTB compare 0 vs 0.5 U competent IGF2BP1. Track ACTB
starts and free ribosomes available for ALDH2. Occupancy counts
protein within active RNA, without withdrawing or duplicating RNA.
Free plus occupied protein stays constant. Assume tail status and
occupancy independent. Release bound protein at the mean shortening
hazard already determined by TENT4A. No second decay control.
"""
from cellmodel import Component, Flow, Quantity, Stock, T, U, control, flow, function, parameter, reads_amount, reads_flow
from runs.contributions import l04_tent4a as tail, translation as tr
from runs.expression_inventory import actb_mrna, cytosol
from runs.nuclear_inventory import cell


@function(units_of="occupied")
def slowly_shortened(occupied: Quantity, protected: Quantity, total: Quantity) -> Quantity:
    if total.value <= 0:
        return 0 * U
    return occupied * (protected / total) if protected.value < total.value else occupied


class ActbTransport(Component):
    source = (
        "R-HSA-428296. Assume 1/T capture at 1 U factor, 1 T transport "
        "residence and no initiation until template release."
    )
    free: Stock = reads_amount(U)
    occupied: Stock = reads_amount(U)
    total: Stock = reads_amount(U)
    protected: Stock = reads_amount(U)
    ribosomes: Stock = reads_amount(U)
    starts: Flow = reads_flow(U / T)
    capture = parameter(1 / (U * T), nonnegative=True)
    arrival = parameter(1 / T, nonnegative=True)
    # O43390, PMID 14623865. Borrow the proposed motoneuron
    # SMN-hnRNP R cargo association for an optional axonal pool.
    # Assume prequalified R, permissive SMN and mutually exclusive
    # transport commitments, without inferring site competition.
    # Match IGF2BP1 timing and masking during transit. Compare ACTB
    # starts and IGF2BP1 available for MAPK4 at fixed active RNA.
    # Count R once in free or axonal, RNA only in total.
    hn: Stock = reads_amount(U)
    axonal: Stock = reads_amount(U)
    _available = tail.unmarked.of(total, occupied + axonal)
    _ax_slow = slowly_shortened.of(axonal, protected, total)
    _ax_loss = tr.actb_decay.shortening * (axonal - _ax_slow + tail.tail.residual * _ax_slow)
    depart = flow(source=hn, target=axonal, rate=capture * hn * _available)
    return_hn = flow(source=axonal, target=hn, rate=arrival * axonal + _ax_loss)
    _slow = slowly_shortened.of(occupied, protected, total)
    _leaving = tr.actb_decay.shortening * (occupied - _slow + tail.tail.residual * _slow)
    bind = flow(source=free, target=occupied, rate=capture * free * _available)
    release = flow(source=occupied, target=free, rate=arrival * occupied + _leaving)
    mask = control(target=starts, replace=tr.actb.loading * ribosomes * _available)


free = cell.stock(cytosol, "available_igf2bp1", U)
occupied = cell.stock(cytosol, "igf2bp1_on_actb", U)
hn = cell.stock(cytosol, "motoneuron_hnrnpr", U)
axonal = cell.stock(cytosol, "hnrnpr_on_axonal_actb", U)
route = ActbTransport(hn=hn, axonal=axonal, free=free, occupied=occupied, total=actb_mrna, protected=tail.protected,
                      ribosomes=tr.free, starts=tr.actb.initiate)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {hn: 0 * U, axonal: 0 * U, free: 0 * U, occupied: 0 * U}

