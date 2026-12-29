"""Nonsecretory ACTB as an illustrative SRP sampling competitor.

P20290 PMID 10982809 and doi:10.1038/s41467-020-19548-5 support
NACA:BTF3 discrimination at SRP receptor recruitment. Assume rapid
NAC exchange in excess over sampled complexes and reversible unproductive
receptor encounters. Count one ribosome, nascent chain and SRP-GTP
through both states, plus one receptor-GTP while docked. Assume release
before hydrolysis and return the same translating cohort to elongation.
No secretory product from ACTB. Compare LAT2 cargo delivery across
BTF3 pulses at fixed NACA, ACTB demand and SRP receptor supply.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l06_srp68 as srp, l06_srpemc as er, translation
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class NascentTriage(Component):
    source = (
        "Assume 1 T NAC assembly at 1 U with stable pairing. Set "
        "sampling at one quarter of LAT2 capture, release after 0.5 T "
        "and docking at one tenth of signal-containing cargo. Assume "
        "half damping at 1 U NAC. No calibration to ACTB."
    )
    alpha: Stock = reads_amount(U)
    beta: Stock = reads_amount(U)
    nac: Stock = reads_amount(U)
    translating: Stock = reads_amount(U)
    primed: Stock = reads_amount(U)
    receptor: Stock = reads_amount(U)
    sampled: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    assembly = parameter(1 / (U * T), nonnegative=True)
    sampling = parameter(1 / (U * T), nonnegative=True)
    release = parameter(2 / T, nonnegative=True)
    docking = parameter(0.1 / (U * T), nonnegative=True)
    pair = cycle(rate=assembly * alpha * beta, per_cycle=[move(1, alpha, nac), spend(1, beta)])
    capture = cycle(rate=sampling * translating * primed,
                    per_cycle=[move(1, translating, sampled), spend(1, primed)])
    reject = cycle(rate=release * sampled,
                   per_cycle=[move(1, sampled, translating), form(1, primed)])
    encounter = cycle(rate=docking * sampled * receptor * (1 * U) / (1 * U + nac),
                      per_cycle=[move(1, sampled, held), spend(1, receptor)], publish_extent=True)
    return_pair = cycle(rate=release * held, per_cycle=[move(1, held, sampled), form(1, receptor)])


alpha, beta, nac, sampled, held = (cell.stock(cytosol, name, U) for name in (
    "free_naca", "free_btf3", "naca_btf3", "actb_srp_gtp", "actb_srp_receptor_gtp",
))
parts: tuple[Component, ...] = (
    NascentTriage(alpha=alpha, beta=beta, nac=nac, translating=translation.actb_engaged,
                  primed=srp.primed, receptor=er.primed, sampled=sampled, held=held),
    Access(pool=srp.primed).named("srp_gtp_access"),
    degradation(nac, 0.05 / T, source="Borrow eEF2 20 T lifetime for the active dimer."),
    *(rule for stock, label in ((alpha, "naca"), (beta, "btf3")) for rule in (
        Access(pool=stock).named(label + "_access"),
        synthesis(stock, 0 * U / T, source="Optional cytosolic arrival."),
        degradation(stock, 0.05 / T, source="Assume same lifetime as paired subunits."),
    )),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (alpha, beta, nac, sampled, held)}
