"""PMID 21102410, HO-1 cleavage in human nuclear extracts. Star-PAP
binds the precursor and recruits CPSF via CPSF160. CPSF73 cuts it.
Resolve cleavage only, ending at the untailed upstream product.
Assume rapid post-cut factor exchange, buffered additional factors
and access to the same nuclear TUT1 as short U6. A precursor pulse
can delay U6 extension and CPSF assembly into other processing sites.
Count both intermediates toward TUT1, only the second toward CPSF.
One downstream fragment per upstream product.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions import l04_cpsf6 as processing, l04_tut1 as transferase
from runs.nuclear_inventory import cell, nucleus


class StarCleavage(Component):
    source = (
        "PMID 21102410 supports order and specificity. Borrow CPSF assembly "
        "1/(U T) encounter and 0.5/T escape for both contacts, and FOS "
        "1/T cleavage. No conversion of hepatocyte copies to active U."
    )
    star: Stock = reads_amount(U)
    cpsf: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    selected: Stock = reads_amount(U)
    assembled: Stock = reads_amount(U)
    cleaved: Stock = reads_amount(U)
    fragment: Stock = reads_amount(U)
    capture = parameter(1 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    activity = parameter(1 / T, nonnegative=True)
    select = cycle(rate=capture * star * precursor,
                   per_cycle=[move(1, precursor, selected), spend(1, star)])
    release = cycle(rate=escape * selected,
                    per_cycle=[move(1, selected, precursor), form(1, star)])
    recruit = cycle(rate=capture * selected * cpsf,
                    per_cycle=[move(1, selected, assembled), spend(1, cpsf)])
    detach = cycle(rate=escape * assembled,
                   per_cycle=[move(1, assembled, selected), form(1, cpsf)])
    cut = cycle(
        rate=activity * assembled,
        per_cycle=[move(1, assembled, cleaved), form(1, fragment), form(1, star), form(1, cpsf)],
        publish_extent=True,
    )


precursor = cell.stock(nucleus, "hmox1_precursor", U)
selected = cell.stock(nucleus, "hmox1_star_pap", U)
assembled = cell.stock(nucleus, "hmox1_star_pap_cpsf", U)
cleaved = cell.stock(nucleus, "hmox1_untailed_upstream", U)
fragment = cell.stock(nucleus, "hmox1_downstream_fragment", U)
parts: tuple[Component, ...] = (
    processing.Access(pool=transferase.active).named("star_pap_access"),
    processing.Access(pool=selected).named("hmox1_selected_access"),
    processing.Access(pool=assembled).named("hmox1_assembled_access"),
    StarCleavage(star=transferase.active, cpsf=processing.complete, precursor=precursor,
                 selected=selected, assembled=assembled, cleaved=cleaved, fragment=fragment),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (precursor, selected, assembled, cleaved, fragment)}
