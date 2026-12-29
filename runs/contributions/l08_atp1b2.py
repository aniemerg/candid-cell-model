"""P14415. ER pairing of ATP1B2 with ATP1A2 feeds the glial surface pump.

GO:0001671 and GO:0005890, PMID 10636900 (nine human isozymes in
Xenopus oocytes): every alpha-beta pair transports and alpha2-beta2
has the lowest apparent K+ affinity. l08_atp1a2 already carries that
midpoint on a preassembled surface cohort. The step added here is
what beta2 decides before the surface: an alpha2 chain reaches
l08_atp1a2.active only after pairing in the ER. Compare Na removal,
K recovery and ATP use by that pump at fixed alpha2 supply across
beta2 supply, and with or without available BiP and ER ATP.

Count alpha2 in unassembled, dimer and surface. Count beta2 in free,
held, dimer and surface. Held also counts one BiP. No N-glycan, FXYD,
COPII or ERAD machinery is assigned. ER cohorts use the cytosol
bookkeeping convention of l05_ficd. Leave the l08_atp1a2 effective
supply at zero when this route is supplied, so surface heterodimers
have one source. Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_ficd import adp_er, atp_er, bip
from runs.contributions.l08_atp1a2 import active as surface
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class BetaTwoPairing(Component):
    source = (
        "PMID 22696220: mouse brain alpha2 and beta2 co-precipitate, "
        "alpha1-beta2 and alpha2-beta1 were not detected, so beta2 "
        "pairs with alpha2 only here. PMID 8702846 (Xenopus oocytes): "
        "unassembled beta stays in the ER on BiP until an alpha "
        "arrives, and BiP residence tracks subunit stability. "
        "Borrowed for human beta2: one BiP per held beta2, protected "
        "from loss, released at pairing. Borrow the l05_ficd capture "
        "law 1/(U² T) with one ER ATP per capture and 1/T exchange. "
        "Assumed: pairing 1/(U T) from either beta2 state and a 2 T "
        "lumped ER exit, Golgi transit and insertion. No measured "
        "rate is transferred."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    chaperone: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    pump: Stock = reads_amount(U)
    atp: Stock = reads_amount(U)
    adp: Stock = reads_amount(U)
    binding = parameter(1 / (U * U * T), nonnegative=True)
    exchange = parameter(1 / T, nonnegative=True)
    pairing = parameter(1 / (U * T), nonnegative=True)
    delivery = parameter(0.5 / T, nonnegative=True)
    hold = cycle(rate=binding * beta * chaperone * atp,
                 per_cycle=[move(1, beta, held), spend(1, chaperone), move(1, atp, adp)])
    let_go = cycle(rate=exchange * held, per_cycle=[move(1, held, beta), form(1, chaperone)])
    pair_free = cycle(rate=pairing * alpha * beta,
                      per_cycle=[spend(1, alpha), spend(1, beta), form(1, dimer)],
                      publish_extent=True)
    pair_held = cycle(rate=pairing * alpha * held,
                      per_cycle=[spend(1, alpha), spend(1, held), form(1, dimer),
                                 form(1, chaperone)], publish_extent=True)
    export = flow(source=dimer, target=pump, rate=delivery * dimer, publish_total=True)


alpha, beta, held, dimer = states = tuple(cell.stock(cytosol, name, U) for name in (
    "er_unassembled_atp1a2", "er_unassembled_atp1b2", "er_bip_atp1b2", "er_atp1a2_atp1b2"))
parts: tuple[Component, ...] = (
    BetaTwoPairing(alpha=alpha, beta=beta, chaperone=bip, held=held, dimer=dimer,
                   pump=surface, atp=atp_er, adp=adp_er).named("l08b_atp1b2_pairing"),
    # Pairing and loss draw on each unassembled chain together.
    Access(pool=alpha).named("l08b_atp1a2_unassembled_access"),
    Access(pool=beta).named("l08b_atp1b2_unassembled_access"),
    *(synthesis(s, 0 * U / T, source="Optional glial chain supply, no message modeled.")
      for s in (alpha, beta)),
    degradation(alpha, 1 / T, source=(
        "PMID 8702846 overexpressed unassembled alpha is degraded "
        "rapidly. Assume a 1 T mean lifetime.")),
    degradation(beta, 0.25 / T, source=(
        "PMID 8702846 unassembled subunits are lost at different "
        "rates. Assume 4 T for free beta2, none while on BiP.")),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
