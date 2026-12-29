"""Q5VV17. doi:10.1038/s41467-018-04620-y reports SKP2/OTUD1
opposition on YAP K63 chains and increased TEAD interaction in human
cell assays. Restrict to a pulse of nuclear-accessible OTUD1. Assume
the imported pY cohort remains eligible and SKP2 has suitable E2.
Each donor denotes one chain package, detached at editing or carried
into the unresolved competent TEAD complex. No proteasomal commitment.
"""
from cellmodel import Component, Quantity, Stock, T, U, cycle, move, parameter, reads_amount, spend
from runs.contributions.l01_pdlim7 import inside, tead, factor
from runs.contributions.l09_skp2 import active as skp2, Tagging, nuclear_donor
from runs.contributions.l09_turnover import Access
from runs.contributions.l09_uchl3 import Deconjugation
from runs.nuclear_inventory import cell, nucleus
from runs.protein_turnover import degradation, synthesis


class YapEditing(Deconjugation):
    source = "Borrow UCHL3 unit cleavage time at 1 U enzyme for complete K63 stripping."


class EnhancedPairing(Component):
    source = "Assume twice the AdhesionYap association rate for the marked form, not a measured ratio."
    marked: Stock = reads_amount(U)
    partner: Stock = reads_amount(U)
    paired: Stock = reads_amount(U)
    capture = parameter(2 / (U * T), nonnegative=True)
    pair = cycle(rate=capture * marked * partner,
                 per_cycle=[move(1, partner, paired), spend(1, marked)], publish_extent=True)


active = cell.stock(nucleus, "nuclear_active_otud1", U)
marked = cell.stock(nucleus, "k63_py_yap1", U)
released = cell.stock(nucleus, "otud1_detached_packages", U)
parts: tuple[Component, ...] = (
    synthesis(active, 0 * U / T, source="Conditional nuclear pulse, no ongoing recruitment."),
    degradation(active, 0.1 / T, source="Borrow 10 T UCHL3 lifetime."),
    Tagging(ligase=skp2, donor=nuclear_donor, client=inside, tagged=marked).named("skp2_mark_yap"),
    Access(pool=marked).named("k63_yap_access"),
    Access(pool=tead).named("yap_tead_partner_access"),
    YapEditing(enzyme=active, adduct=marked, peptide=inside, free=released),
    EnhancedPairing(marked=marked, partner=tead, paired=factor),
)
start: dict[Stock, Quantity] = {s: 0 * U for s in (active, marked, released)}
