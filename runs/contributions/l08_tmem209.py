"""Q96SK2. TMEM209 shelters unassembled NUP205 on its way into pores.

GO:0005635, PMID 22719065 (human lung cancer cell lines, normal
expression largely testis): TMEM209 is an integral nuclear envelope
protein, NUP205 is its mass-spectrometry partner, it stabilizes
NUP205 and through that raises nuclear c-Myc. Only the ordinary
transport mechanism is taken from that context.

Cargo one is NUP205. Free copies in l08_nup205 had no loss. They now
retire at a first-order rate unless held 1:1 on TMEM209, and a held
copy can still join an NUP93-NUP35-NUP155 set, which frees TMEM209.
More NUP205 then reaches NUP93 modules, scaffolds and NUP62 channels,
which scale XPOT passage and NTF2 Ran import. Cargo two is c-Myc. An
optional cytosolic cohort enters the nuclear MYC-family pool of
l05_mir93_locus at a rate scaled by the same channel count, where
MAX pairing, MIR9-3 and NCL transcription read it. Compare channels
and nuclear MYC targets across TMEM209 supply at fixed NUP205,
partner set and cytosolic MYC input.

Count NUP205 in free, held, NUP93 modules and later pore states, and
TMEM209 in free and held. Nuclear envelope cohorts keep the cytosol
bookkeeping of the pore modules. Hepatocyte NUP205 total 67496
copies/cell (PMID 35579278 EV2 Tab3 row 7797) and half-lives 218.046
and 229.825 h (PMID 29449567 Data 2 row 3154) describe mostly pore
bound protein and are not mapped to the free pool or to T.
Implemented without execution, illustrative U,T scale.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, flow, form, move, parameter, reads_amount, spend
from runs.contributions.l05_mir93_locus import factor
from runs.contributions.l08_nup205 import partners, subunit
from runs.contributions.l08_nup62 import channel, route as pore_assembly
from runs.contributions.l08_nup93 import nup93
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class Nup205Shelter(Component):
    source = (
        "PMID 22719065 gives the partner and the direction of the "
        "effect, no stoichiometry or rate. Assumed: one NUP205 per "
        "TMEM209, 1/(U T) capture and 2 T residence. Borrow the "
        "l08_nup205 completion scale 1/(32 U T) for a held copy "
        "joining a partner set, so shelter changes loss and not "
        "assembly speed."
    )
    shelter: Stock = reads_amount(U)
    subunit: Stock = reads_amount(U)
    held: Stock = reads_amount(U)
    partners: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    off = parameter(0.5 / T, nonnegative=True)
    association = parameter(1 / (32 * U * T), nonnegative=True)
    hold = cycle(rate=capture * shelter * subunit,
                 per_cycle=[spend(1, shelter), move(1, subunit, held)])
    let_go = cycle(rate=off * held, per_cycle=[move(1, held, subunit), form(1, shelter)])
    hand_over = cycle(rate=association * held * partners,
                      per_cycle=[spend(1, held), form(1, shelter), move(1, partners, complete)],
                      publish_extent=True)


class MycPoreEntry(Component):
    source = (
        "PMID 22719065 links NUP205 stability to nuclear c-Myc. "
        "Hypothesis: entry is limited by channel number. Borrow the "
        "l08_ran_import low-occupancy scale (background + channels) "
        "/ background. Assumed 0.5/T at the 1 U reference abundance. "
        "That rate absorbs importins, the Ran gradient and cargo "
        "release. MYC holds no channel in transit."
    )
    cargo: Stock = reads_amount(U)
    nuclear: Stock = reads_amount(U)
    channels: Stock = reads_amount(U)
    uptake = parameter(0.5 / T, nonnegative=True)
    # background is bounded below at 0.001 U in l08_nup62.
    enter = flow(source=cargo, target=nuclear,
                 rate=uptake * cargo * (channels + pore_assembly.background)
                 / pore_assembly.background, publish_total=True)


shelter, held, waiting = states = tuple(cell.stock(cytosol, name, U) for name in (
    "ne_free_tmem209", "ne_tmem209_nup205", "cytosolic_myc_awaiting_import"))
parts: tuple[Component, ...] = (
    Nup205Shelter(shelter=shelter, subunit=subunit, held=held, partners=partners,
                  complete=nup93).named("l08b_tmem209_nup205_shelter"),
    MycPoreEntry(cargo=waiting, nuclear=factor, channels=channel).named("l08b_myc_pore_entry"),
    # Free NUP205 and partner sets keep their policies in l08_nup205.
    Access(pool=shelter).named("l08b_tmem209_free_access"),
    synthesis(shelter, 0 * U / T, source="Optional TMEM209 supply, no message modeled."),
    degradation(shelter, 0.1 / T, source="Assume a 10 T lifetime while unoccupied."),
    degradation(subunit, 0.1 / T, source=(
        "PMID 22719065 less NUP205 without TMEM209. Assume 10 T for "
        "unassembled, unsheltered NUP205. Replaces the earlier "
        "no-loss pulse, so a supplied free cohort now decays.")),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
