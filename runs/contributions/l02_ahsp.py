"""Q9NZD4. AHSP holds free alpha-globin until a gamma chain takes it.

PMID 12066189 (Kihm 2002): AHSP forms a stable complex with free
alpha-hemoglobin, not with beta chains or the assembled tetramer,
and protects it from precipitation in solution and in cells.
PMID 15550245 (Feng 2004): the contact resembles the alpha1-beta1
interface and is weaker, so a beta chain competes AHSP off.
PMID 15931225 (Feng 2005): bound oxidized alpha chain adopts a
bis-histidyl heme that resists redox chemistry and heme loss.
PMID 17607360 (Yu 2007): AHSP promotes folding of newly made
alpha-globin and its incorporation into hemoglobin, and nascent
free alpha chains are unstable in erythroid precursors without it.
None of the four reports an affinity or rate.

Client. The alpha-globin chain of l04_pabpc4 otherwise sits in a
free pool with a 20 T loss. A supplied AHSP cohort reversibly holds
it, outside that loss. A free G-gamma chain of l08_hbg2 displaces
AHSP and captures two hemes, forming the same alpha:gamma dimer as
direct pairing and returning AHSP. The released folded chain then
enters HbF tetramers and their oxygen states. Compare free alpha
chain, dimer formation, HbF and oxygen occupancy at matched alpha
and limiting gamma messages or heme, with and without AHSP.

Assumed: gamma displaces AHSP as beta does (the adult beta chain is
not yet a stock here), heme is counted at pairing as in the direct
route, and handoff is twice direct pairing to encode the reported
help with incorporation. Oxidized bound states, reactive oxygen and
precipitates are not represented. Supply is zero by default.
Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l03_gower import heme
from runs.contributions.l04_pabpc4 import product as alpha
from runs.contributions.l08_hbg2 import gamma, pair
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class AlphaGlobinEscort(Component):
    source = (
        "PMID 12066189, 15550245, 17607360. Assumed scales: 2/(U T) "
        "capture and 2 T residence, the reversible occupancy used for "
        "this message's PABPC4, and displacement at 1/(U2 T), twice "
        "the 0.5/(U2 T) direct pairing of l03_gower. One alpha chain "
        "per AHSP, two hemes per dimer. AHSP is retained."
    )
    chaperone: Stock = reads_amount(U)
    client: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    heme: Stock = reads_amount(U)
    dimer: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    displacement = parameter(1 / (U * U * T), nonnegative=True)
    hold = cycle(rate=capture * chaperone * client,
                 per_cycle=[move(1, chaperone, held), spend(1, client)])
    slip = cycle(rate=off * held,
                 per_cycle=[move(1, held, chaperone), form(1, client)])
    deliver = cycle(rate=displacement * held * partner * heme,
                    per_cycle=[move(1, held, chaperone), spend(1, partner), spend(2, heme),
                               form(1, dimer)], publish_extent=True)


ahsp, held = states = tuple(cell.stock(cytosol, name, U) for name in (
    "free_ahsp", "ahsp_alpha_globin",
))
parts: tuple[Component, ...] = (
    synthesis(ahsp, 0 * U / T, source="Optional erythroid AHSP cohort. Abundance not supplied."),
    degradation(ahsp, 0.05 / T, source="Assume the 20 T free lifetime used for the alpha chain."),
    Access(pool=ahsp).named("l02b_free_ahsp_access"),
    Access(pool=held).named("l02b_ahsp_alpha_globin_access"),
    AlphaGlobinEscort(chaperone=ahsp, client=alpha, held=held, partner=gamma, heme=heme,
                      dimer=pair).named("l02b_ahsp_alpha_globin_escort"),
)
# Held counts one AHSP and one alpha chain without heme. Each
# delivery adds one alpha:gamma dimer holding two hemes.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
