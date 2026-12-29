"""Furin S1 cleavage makes the NOTCH1 heterodimer that leaves the Golgi.

At matched Golgi pre-NOTCH1 vary active furin and compare surface
receptor of both EGF12 forms, DLL1 capture and ADAM10 stubs. Cleaving
the O-fucose form ends its chance of Fringe extension, so furin and
Fringe draw on the same precursor. The two fragments stay together,
one precursor gives one heterodimer and nothing is released. Furin is
shared with E-cadherin prodomain removal and retained.
Implemented, not exercised.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount
from runs.contributions.l02_notch_fringe import (
    cleaved_galactosylated, cleaved_marked, cleaved_plain, cleaved_sialylated,
    galactosylated, marked, plain, sialylated,
)
from runs.contributions.l06_cdh1_cleavage import furin


class NotchS1Cleavage(Component):
    source = (
        "R-HSA-1912372 for Fringe-modified and R-HSA-1912369 for "
        "unextended pre-NOTCH, P09958 on P46531. PMID 9244302 Notch is cleaved "
        "in the trans-Golgi and reaches the surface as a heterodimer, "
        "PMID 10075724 and PMID 10935626 event references. Fringe acts "
        "earlier in the Golgi, so cleavage of the unextended form is "
        "allowed and removes it from the Fringe substrate pool. Borrow "
        "the dilute furin 1/(U T) used for E-cadherin, equal for both "
        "glycoforms, including the galactose-extended form made in "
        "l11_notch_galactose and the sialylated form of l11_notch_sialic. "
        "Assume export of uncleaved NOTCH1 is negligible, "
        "a simplification since furin-resistant NOTCH1 can still reach "
        "the surface at reduced level. Calcium and the noncovalent "
        "contact are assumed stable. Furin supply and loss stay in "
        "l06_cdh1_cleavage. PCSK7 is not applied to NOTCH1."
    )
    enzyme: Stock = reads_amount(U)
    plain: Stock = reads_amount(U)
    marked: Stock = reads_amount(U)
    plain_cut: Stock = reads_amount(U)
    marked_cut: Stock = reads_amount(U)
    extended: Stock = reads_amount(U)
    extended_cut: Stock = reads_amount(U)
    capped: Stock = reads_amount(U)
    capped_cut: Stock = reads_amount(U)
    activity = parameter(1 / (U * T), nonnegative=True)
    cut_plain = cycle(rate=activity * enzyme * plain,
                      per_cycle=[move(1, plain, plain_cut)], publish_extent=True)
    cut_marked = cycle(rate=activity * enzyme * marked,
                       per_cycle=[move(1, marked, marked_cut)], publish_extent=True)
    cut_extended = cycle(rate=activity * enzyme * extended,
                         per_cycle=[move(1, extended, extended_cut)], publish_extent=True)
    cut_capped = cycle(rate=activity * enzyme * capped,
                       per_cycle=[move(1, capped, capped_cut)], publish_extent=True)


parts: tuple[Component, ...] = (
    NotchS1Cleavage(enzyme=furin, plain=plain, marked=marked, plain_cut=cleaved_plain,
                    marked_cut=cleaved_marked, extended=galactosylated,
                    extended_cut=cleaved_galactosylated, capped=sialylated,
                    capped_cut=cleaved_sialylated).named("l11b_notch1_s1_cleavage"),
)
start: dict[Stock, Quantity] = {}
