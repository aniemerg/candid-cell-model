"""Q8WXS8. ADAMTS14 on pN-collagen I and on lysyl oxidase.

PMID 11741898 (Colige 2002): ADAMTS-14 is closely related to
ADAMTS-2 and ADAMTS-3 and is a candidate aminoprocollagen peptidase.
Type I aminopropeptide removal can occur without ADAMTS-2. The
UniProt function statement assigns that residual activity to
ADAMTS14. PMID 31152061 (Rosell-Garcia 2019, mouse skin fibroblasts
and HEK293): ADAMTS2 and ADAMTS14 cut the lysyl oxidase precursor
between Asp218 and Tyr219, about 50 residues after the BMP1 site.
The stretch between the two sites carries sulfated tyrosines that
contribute to collagen binding. No kinetic constants supplied.

Two clients share one supplied extracellular ADAMTS14 cohort.
First, the pN-collagen I pools of l02_adamts2 gain a second
N-proteinase, held on the trimer for one cut and returned with one
propeptide set, feeding the same collagen and tip pools. Second,
pro-LOX and BMP1-processed LOX of l09_bmp1 are trimmed to a short
LOX that lacks the sulfotyrosine stretch. Short LOX still oxidizes
C-cleaved collagen but at a quarter of the coefficient, so the cut
lowers LOX availability to collagen without removing the enzyme.
Elastin, cartilage tip and fibulin routes read only the long form.
Compare allysine formation, active long LOX and pN-I residence at
matched inputs as ADAMTS14 varies, with ADAMTS2 present or absent.

Assumed: ADAMTS2-equal capture and cleavage on every substrate, and
the quarter coefficient, which encodes the reported direction only.
ADAMTS2 trimming of LOX is not added here. Extracellular pools are
indexed under cytosol as in the owners. Supply is zero by default.
Implemented without execution.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l01_pcolce2 import collagen
from runs.contributions.l02_adamts2 import NTerminalProcessing, first_fragment, pn_hyl, pn_lys
from runs.contributions.l02_hydroxyallysine import tip
from runs.contributions.l09_bmp1 import aldehyde, ammonia, oxidase, peptide, peroxide, precursor
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class LoxTrimming(Component):
    source = (
        "PMID 31152061. Borrow the ADAMTS2 pN-collagen scales, 1/(U T) "
        "capture and 1 T bound cleavage, for both LOX forms. One cut "
        "per LOX. From pro-LOX the released piece is the propeptide "
        "with the sulfotyrosine stretch, counted as one propeptide. "
        "From processed LOX it is the stretch alone. Enzyme retained."
    )
    enzyme: Stock = reads_amount(U)
    pro: Stock = reads_amount(U)
    long: Stock = reads_amount(U)
    held_pro: Stock = reads_amount(U)
    held_long: Stock = reads_amount(U)
    short: Stock = reads_amount(U)
    propeptide: Stock = reads_amount(U)
    stretch: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    cut = parameter(1 / T, nonnegative=True)
    engage_pro = cycle(rate=capture * enzyme * pro,
                       per_cycle=[move(1, pro, held_pro), spend(1, enzyme)])
    trim_pro = cycle(rate=cut * held_pro,
                     per_cycle=[move(1, held_pro, short), form(1, enzyme), form(1, propeptide)],
                     publish_extent=True)
    engage_long = cycle(rate=capture * enzyme * long,
                        per_cycle=[move(1, long, held_long), spend(1, enzyme)])
    trim_long = cycle(rate=cut * held_long,
                      per_cycle=[move(1, held_long, short), form(1, enzyme), form(1, stretch)],
                      publish_extent=True)


class ShortLoxOxidation(Component):
    source = (
        "PMID 31152061 for weaker collagen binding without the "
        "sulfotyrosine stretch. Assumed 0.25/(U T), a quarter of the "
        "l09_bmp1 coefficient. Same products per oxidized lysine. "
        "Oxygen and water implicit as there."
    )
    oxidase: Stock = reads_amount(U)
    substrate: Stock = reads_amount(U)
    aldehyde: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    ammonia: Stock = reads_amount(U)
    catalysis = parameter(0.25 / (U * T), nonnegative=True)
    oxidize = cycle(rate=catalysis * oxidase * substrate,
                    per_cycle=[spend(1, substrate), form(1, aldehyde), form(1, peroxide),
                               form(1, ammonia)], publish_extent=True)


active, held_lys, held_hyl, held_pro, held_long, short, stretch = states = tuple(
    cell.stock(cytosol, name, U) for name in (
        "extracellular_active_adamts14", "adamts14_pn_collagen_i_lys",
        "adamts14_pn_collagen_i_hyl", "adamts14_prolox", "adamts14_lox",
        "extracellular_short_lox", "lox_sulfotyrosine_stretch",
    )
)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Optional mature extracellular ADAMTS14 cohort."),
    degradation(active, 0.05 / T, source="Borrow the free ADAMTS2 20 T lifetime."),
    Access(pool=active).named("l02b_adamts14_access"),
    NTerminalProcessing(free=active, precursor=pn_lys, held=held_lys, product=collagen,
                        fragment=first_fragment).named("l02b_adamts14_i_lys"),
    NTerminalProcessing(free=active, precursor=pn_hyl, held=held_hyl, product=tip,
                        fragment=first_fragment).named("l02b_adamts14_i_hyl"),
    LoxTrimming(enzyme=active, pro=precursor, long=oxidase, held_pro=held_pro,
                held_long=held_long, short=short, propeptide=peptide,
                stretch=stretch).named("l02b_adamts14_lox_trimming"),
    ShortLoxOxidation(oxidase=short, substrate=collagen, aldehyde=aldehyde, peroxide=peroxide,
                      ammonia=ammonia).named("l02b_short_lox_oxidation"),
    degradation(short, 0.05 / T, source="Borrow the 20 T lifetime of long active LOX."),
)
# Each held state counts one ADAMTS14 and one substrate. Long plus
# short LOX plus held forms conserve LOX catalytic domains apart
# from loss. Unoxidized plus aldehyde-bearing collagen is unchanged.
start: dict[Stock, Quantity] = {s: 0 * U for s in states}
