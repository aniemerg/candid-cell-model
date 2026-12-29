"""At fixed additional apo input vary PNPO delivery, following ALT1
competition and SEPSECS substrate capture. One tetramer counts four
chains and four retained PLP even when carrying two tRNAs.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l02_pnpo import plp
from runs.contributions.l05_eefsec import sepsecs
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell


class SepSecsCofactor(Component):
    source = (
        "CPX-26538 four Q9HD40, four CHEBI:597326, two tRNAs. "
        "PMID 19608919. Track additional PLP loading per chain equivalent "
        "without inferring that it precedes oligomerization. Collect "
        "four loaded equivalents per available tetramer. Assume unit "
        "capture at 1 U PLP and 1/T fractional collection with buffered "
        "ordering. l05_eefsec retains basal supply, loss and both RNA "
        "encounters. PMID 35579278 total copies cannot fix active fraction."
    )
    apo: Stock = reads_amount(U)
    cofactor: Stock = reads_amount(U)
    loaded: Stock = reads_amount(U)
    complete: Stock = reads_amount(U)
    binding = parameter(1 / (U * T), nonnegative=True)
    assembly = parameter(0.25 / T, nonnegative=True)
    capture = cycle(rate=binding * apo * cofactor,
                    per_cycle=[move(1, apo, loaded), spend(1, cofactor)])
    collect = cycle(rate=assembly * loaded,
                    per_cycle=[spend(4, loaded), form(1, complete)], publish_extent=True)


apo = cell.stock(cytosol, "apo_sepsecs_chain_equivalents", U)
loaded = cell.stock(cytosol, "plp_sepsecs_chain_equivalents", U)
route = SepSecsCofactor(apo=apo, cofactor=plp, loaded=loaded, complete=sepsecs)
parts: tuple[Component, ...] = (route,)
start: dict[Stock, Quantity] = {apo: 0 * U, loaded: 0 * U}
