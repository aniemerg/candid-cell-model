"""Compare VAMP2 delivery with a distinct synaptophysin cargo pulse.

Count occupied teams against free KIF1A. Sum supplied, moving and
terminal cargo. During transit each carrier retains one GTP-Rab33A
until delivery releases GDP-Rab and phosphate. Add bound nucleotides
to the soluble inventory. Omit terminal fusion and axon geometry.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, proportional, reads_amount, share, spend
from runs.contributions.l06_ift74 import polymer
from runs.contributions.l08_vglut1 import vesicle
from runs.contributions.l10_cyclase import gdp, gtp
from runs.contributions.l10_exchange import adp_c, atp_c
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.l12_kif1a import motor
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AxonalSorting(Component):
    source = (
        "Q14088 RHEA:19669. PMID 22972995 developing neurons support "
        "Rab33A-dependent anterograde synaptophysin transport. PMID "
        "7539720 motivates KIF1A as shared carrier motor. Assume a "
        "distinct cargo cohort, no direct Rab-motor interaction required. "
        "Borrow KIF1A track and ATP scales, assume one GTP hydrolysis "
        "at unloading, rapid Rab return and 1/T exchange and loading "
        "at unit inputs. Buffer protons and water. Share resting Rab "
        "between exchange and loss above two pools/T."
    )
    resting: Stock = reads_amount(U)
    active: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    motor: Stock = reads_amount(U)
    track: Stock = reads_amount(U)
    cargo: Stock = reads_amount(U)
    moving: Stock = reads_amount(U)
    delivered: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(resting, capacity=ceiling * resting, grant=proportional)
    exchange = parameter(1 / (U * T), nonnegative=True)
    capture = parameter(1 / (U * U * T), nonnegative=True)
    travel = parameter(1 / (U * T), nonnegative=True)
    prime = cycle(rate=exchange * resting * gtp,
                  per_cycle=[move(1, resting, active), move(1, gtp, gdp)])
    load = cycle(rate=capture * active * cargo * motor,
                 per_cycle=[move(1, cargo, moving), spend(1, active), spend(1, motor)])
    arrive = cycle(rate=travel * moving * atp * track / (track + 1 * U),
                   per_cycle=[move(1, moving, delivered), form(1, resting), form(1, motor),
                              move(1, atp, adp), form(2, pi)], publish_extent=True)


resting, active, cargo, moving = (
    cell.stock(cytosol, name, U) for name in
    ("rab33a_gdp", "rab33a_gtp", "golgi_synaptophysin", "kif1a_rab33a_synaptophysin")
)
delivered = cell.stock(vesicle, "delivered_synaptophysin", U)
parts: tuple[Component, ...] = (
    AxonalSorting(resting=resting, active=active, gtp=gtp, gdp=gdp, motor=motor,
                  track=polymer, cargo=cargo, moving=moving, delivered=delivered,
                  atp=atp_c, adp=adp_c, pi=phosphate_c),
    synthesis(resting, 0 * U / T, source="Optional GDP-bound input including nucleotide."),
    degradation(resting, 0.02 / T, source="Remove resting Rab with GDP on KIF1A lifetime scale."),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (resting, active, cargo, moving, delivered)}
