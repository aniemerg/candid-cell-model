"""PMID 17024186. Human U2AF65 recruits CFIm59 and enhances
cleavage in vitro. Test an eligible ACTB terminal exon as a
hypothesis. Use the additional Pol II cohort in l09_xrn2_pol,
starting before cleavage instead of after. Debit the polymerase
from accessibility.free when supplying precursor. No overlap
with the transcription module's messages. Count one Pol II in
precursor and all intermediates until transfer to stalled.
Track upstream products separately, with tailing outside the pulse.

Model a homotypic CFIm59 tetramer (two CPSF7 and two NUDT21,
as for CPSF6 in l04_cfim). Compare CPSF7 at matched dimer for
CPSF6 assembly, free U2AF and XRN2 engagement. Buffer CstF,
other accessory proteins and water. Return all recruited factors
at cleavage. Each cut leaves one RNA with Pol II.

PMID 29276085. CFIm59 RS contacts FIP1 and hyperphosphorylation
inhibits that contact. Treat assembled CFIm59 as competent. Reserve
one CPSF with two FIP1 copies (l04_fip1l1), assuming one productive
interface. Compare available FIP1 at matched CPSF30 and scaffold
for terminal cleavage versus FOS core assembly. Include docked in
Pol II, U2AF, CFIm59 and CPSF totals.

PMID 35177536 and R-HSA-9770564. Require one CLP1:PCF11
for both cleavage routes. Assume Pol II-associated recruitment
coincident with terminal recognition. Count recognized, recruited
and docked in the dimer total until cleavage or abort. At fixed
FOS precursor vary PCF11 and follow ACTB tailing and XRN2 entry.
CLP1 is retained without attributing kinase activity to this step.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_cfim as small, l04_cpsf6 as cpa, l04_u2af as splice
from runs.contributions.l04_cfiim import dimer as cfii
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_xrn2_pol import stalled
from runs.nuclear_inventory import cell, nucleus


class TerminalExon(Component):
    source = (
        "Borrow 1 T association at unit inputs from CFIm assembly and "
        "0.5/T escape from CPSF. Assume basal 1/(U T) cleavage and "
        "brief basal CPSF encounters. Assume docking at 4.5/(U T) "
        "and cutting at 4/T with 0.5/T escape. At unit CPSF, "
        "mean time to cut from recruited is 0.5 T including retries "
        "if CFIm stays, matching the earlier twofold enhancement."
    )
    dimer: Stock = reads_amount(U)
    large: Stock = reads_amount(U)
    partial: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    auxiliary: Stock = reads_amount(U)
    enzyme: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    recognized: Stock = reads_amount(U)
    recruited: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    upstream: Stock = reads_amount(U)
    downstream: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    cleavage = parameter(1 / (U * T), nonnegative=True)
    first = cycle(rate=capture * dimer * large,
                  per_cycle=[move(1, dimer, partial), spend(1, large)])
    second = cycle(rate=capture * partial * large,
                   per_cycle=[move(1, partial, factor), spend(1, large)])
    # Preserve 1 T recognition at unit U2AF and 0.1 U CF II as in FOS.
    termination: Stock = reads_amount(U)
    recruitment = parameter(10 / (U * U * T), nonnegative=True)
    bind = cycle(rate=recruitment * precursor * auxiliary * termination,
                 per_cycle=[move(1, precursor, recognized), spend(1, auxiliary), spend(1, termination)])
    detach = cycle(rate=escape * recognized,
                   per_cycle=[move(1, recognized, precursor), form(1, auxiliary), form(1, termination)])
    recruit = cycle(rate=capture * recognized * factor,
                    per_cycle=[move(1, recognized, recruited), spend(1, factor)])
    release = cycle(rate=escape * recruited,
                    per_cycle=[move(1, recruited, recognized), form(1, factor)])
    basal = cycle(rate=cleavage * enzyme * recognized,
                  per_cycle=[move(1, recognized, downstream), form(1, upstream), form(1, auxiliary), form(1, termination)],
                  publish_extent=True)
    contact = parameter(4.5 / (U * T), nonnegative=True)
    cutting = parameter(4 / T, nonnegative=True)
    dock = cycle(rate=contact * enzyme * recruited,
                 per_cycle=[move(1, recruited, docked), spend(1, enzyme)])
    disengage = cycle(rate=escape * docked,
                      per_cycle=[move(1, docked, recruited), form(1, enzyme)])
    enhanced = cycle(rate=cutting * docked,
                     per_cycle=[move(1, docked, downstream), form(1, upstream), form(1, enzyme),
                                form(1, auxiliary), form(1, factor), form(1, termination)], publish_extent=True)


large, partial, factor, precursor, recognized, recruited, docked, upstream = states = tuple(
    cell.stock(nucleus, key, U) for key in (
        "available_cpsf7", "nudt21_dimer_one_cpsf7", "cpsf7_cfim",
        "actb_terminal_pol", "actb_terminal_pol_u2af", "actb_terminal_pol_u2af_cfim59",
        "actb_terminal_pol_u2af_cfim59_cpsf", "actb_terminal_cleaved_upstream",
    )
)
parts: tuple[Component, ...] = (
    Access(pool=small.dimer).named("nudt21_dimer_access"),
    Access(pool=large).named("cpsf7_access"),
    Access(pool=recognized).named("terminal_actb_u2af_access"),
    Access(pool=recruited).named("terminal_actb_cfim59_access"),
    Access(pool=docked, ceiling=5 / T).named("terminal_actb_fip1_access"),
    TerminalExon(termination=cfii, docked=docked, dimer=small.dimer, large=large, partial=partial, factor=factor,
                 auxiliary=splice.free_u2af, enzyme=cpa.complete, precursor=precursor,
                 recognized=recognized, recruited=recruited, upstream=upstream, downstream=stalled),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in states}


