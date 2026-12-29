"""Conditional ZEB1 reporter under PRDM14 and PRC2 control.

Q9GZV8 GO:1990226. Human ESC chromatin and reporter data (PMID
23280602) support PRDM14-dependent recruitment of PRC2 at ZEB1.
Represent recruitment by reversible promoter silencing sensitive to
both assembled PRC2 pools. Assume equal access and negligible depletion
at the small reporter weight. This is local state, with no additional
H3 writing or assignment of global marks to individual genes.

At unit PRDM14 and unit combined PRC2 assume silencing at 1/T and
2 T residence, on the common promoter scale. Assume binding and
silencing are concerted. Only open, unsilenced sites yield transcripts.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, parameter, reads_amount, spend
from runs import accessibility as ac
from runs.contributions import l04_zeb2 as promoter, transcription as tx
from runs.nuclear_inventory import bound1, bound2, cell, nucleus


class PolycombSilencing(Component):
    source = "Q9GZV8. One PRDM14 commitment per silenced reporter unit."
    factor: Stock = reads_amount(U)
    first: Stock = reads_amount(U)
    second: Stock = reads_amount(U)
    vacant: Stock = reads_amount(U)
    silent: Stock = reads_amount(U)
    association = parameter(1 / (U * U * T), nonnegative=True)
    reset = parameter(0.5 / T, nonnegative=True)
    silence = cycle(
        rate=association * factor * vacant * (first + second),
        per_cycle=[spend(1, factor), spend(1, vacant), form(1, silent)],
    )
    reopen = cycle(
        rate=reset * silent,
        per_cycle=[spend(1, silent), form(1, factor), form(1, vacant)],
    )


class ZEB1Reporter(promoter.CadherinTranscription):
    source = "PMID 23280602. Use the same accessible site allocation as CDH1."


free = cell.stock(nucleus, "free_prdm14", U)
vacant = cell.stock(nucleus, "zeb1_vacant", U)
silent = cell.stock(nucleus, "zeb1_prdm14_silent", U)
rna = cell.stock(nucleus, "zeb1_reporter_rna", U)
parts: tuple[Component, ...] = (
    PolycombSilencing(factor=free, first=bound1, second=bound2, vacant=vacant, silent=silent),
    ZEB1Reporter(
        vacant=vacant, opened=ac.opened, closed=ac.closed, productive=ac.productive,
        actb=tx.actb_available, aldh2=tx.aldh2_available, rna=rna,
    ),
)
# Optional factor pulse. Match CDH1 background weight.
start: dict[Stock, Quantity] = {free: 0 * U, vacant: 0.001 * U, silent: 0 * U, rna: 0 * U}
