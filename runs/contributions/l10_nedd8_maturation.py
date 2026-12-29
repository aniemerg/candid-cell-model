"""R-HSA-5690808. UCHL3 and SENP8 trim the NEDD8 precursor.

The cell so far only recycles mature NEDD8 from SENP8 editing while
NUB1 and retired cullins remove it. This adds the entry step. With a
precursor supply compare UBA3-NAE1 loading, loaded UBE2M and UBE2F,
and cullin activation with and without UCHL3 or SENP8. Only trimmed
NEDD8 ends in the Gly-Gly that the E1 can adenylate, so processing sets
how much new modifier reaches activation in l10_uba3. Each event moves
one precursor to the mature free pool and releases one C-terminal
peptide. The precursor supply defaults to zero so existing NEDD8
balances are unchanged until it is switched on. Implemented and
parse-checked only. Not run.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount
from runs.contributions.l09_senp8 import active as senp8, blocked, mature
from runs.contributions.l09_uchl3 import active as uchl3
from runs.contributions.l09_turnover import Access
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import synthesis


class PrecursorTrimming(Component):
    source = (
        "Reactome R-HSA-5690808, Q15843 with P15374 and Q96LD8. Wada et "
        "al. 1998 BBRC 251:688 (PMID 9790970): recombinant UCH-L3, not "
        "UCH-L1, cleaves the NEDD8 C terminus. Wu et al. 2003 J Biol "
        "Chem 278:28882 (PMID 12759363): recombinant human DEN1 (SENP8) "
        "hydrolyzes C-terminal derivatives of Nedd8. Neither gives a "
        "rate for the natural precursor. "
        "Borrowed: the l09_uchl3 dilute 1/(U T) efficiency for UCHL3, "
        "and the l09_senp8 0.5/T turnover with 0.25 U midpoint for "
        "SENP8. "
        "Assumed: the isopeptide UBE2M conjugate of l09_senp8 competes "
        "at the SENP8 site with the same midpoint, no competition from "
        "ubiquitin adducts on dilute UCHL3, buffered water, and no "
        "other route to mature NEDD8. The older SENP8 editing law does "
        "not see the precursor, a small omission while it stays well "
        "below 0.25 U."
    )
    uchl3: Stock = reads_amount(U)
    senp8: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    competitor: Stock = reads_amount(U)
    mature: Stock = reads_amount(U)
    tail: Stock = reads_amount(U)
    efficiency = parameter(1 / (U * T), nonnegative=True)
    turnover = parameter(0.5 / T, nonnegative=True)
    half = parameter(0.25 * U, within=(0.001, 1000))
    trim_uchl3 = cycle(
        rate=efficiency * uchl3 * precursor,
        per_cycle=[move(1, precursor, mature), form(1, tail)], publish_extent=True,
    )
    trim_senp8 = cycle(
        rate=turnover * senp8 * precursor / (half + precursor + competitor),
        per_cycle=[move(1, precursor, mature), form(1, tail)], publish_extent=True,
    )


precursor = cell.stock(cytosol, "nedd8_precursor", U)
tail = cell.stock(cytosol, "nedd8_c_terminal_peptides", U)
parts: tuple[Component, ...] = (
    PrecursorTrimming(uchl3=uchl3, senp8=senp8, precursor=precursor, competitor=blocked,
                      mature=mature, tail=tail).named("l10_nedd8_precursor_trimming"),
    Access(pool=precursor).named("l10_nedd8_precursor_access"),
    synthesis(precursor, 0 * U / T,
              source="Optional supply lumping NEDD8 transcription and translation. No Translation exists."),
)
start: dict[Stock, Quantity] = {precursor: 0 * U, tail: 0 * U}
