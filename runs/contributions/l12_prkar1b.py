"""Optional mobile RI beta dimers beyond the buffered regulation of
resting PKA. PMID 22797896 resolves RI beta(2):C(2). P31321 and
PMID 21812984 support inhibition. Use the accessible cytosolic subset
only, assigning both C positions to shared catalytic alpha.

Compare 0 and 0.5 U extra dimers during the same adrenergic pulse.
Track available kinase for PLN and free cAMP for PDEs. Add one C for
half and two for full to kinase balances, four cAMP per saturated
dimer to cyclic nucleotide balance. Total regulatory dimers fixed.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_pkig import active, camp
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class RIbeta(Component):
    source = (
        "Sequential capture at assumed 1/(U T) per vacant site. Lump two "
        "cAMP sites per regulatory chain into concerted saturation and "
        "C release from complete tetramers. Use 1 T opening at unit "
        "signal as in l03_pkig and 2 T nucleotide residence. Omit "
        "partially liganded states and basal release during pulse."
    )
    dimer: Stock = reads_amount(U)
    kinase: Stock = reads_amount(U)
    half: Stock = reads_amount(U)
    full: Stock = reads_amount(U)
    signal: Stock = reads_amount(U)
    saturated: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    opening = parameter(1 / (U * U * U * U * T), nonnegative=True)
    release = parameter(0.5 / T, nonnegative=True)
    first = cycle(rate=2 * capture * dimer * kinase,
                  per_cycle=[move(1, dimer, half), spend(1, kinase)])
    second = cycle(rate=capture * half * kinase,
                   per_cycle=[move(1, half, full), spend(1, kinase)])
    activate = cycle(rate=opening * full * signal * signal * signal * signal,
                     per_cycle=[move(1, full, saturated), spend(4, signal), form(2, kinase)],
                     publish_extent=True)
    unload = cycle(rate=release * saturated,
                   per_cycle=[move(1, saturated, dimer), form(4, signal)])


dimer, half, full, saturated = stocks = tuple(
    cell.stock(cytosol, "prkar1b_dimer_" + state, U)
    for state in ("free", "one_c", "two_c", "four_camp")
)
parts: tuple[Component, ...] = (
    RIbeta(dimer=dimer, kinase=active, half=half, full=full, signal=camp, saturated=saturated),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in stocks}
