"""A selected GPX1 ribosome cohort uses the existing PSTK product.

UniProt Q9HD40 gives SEPSECS stoichiometry. P57772 RHEA:19669 and
PMIDs 27708257, 35709277 motivate one EEFSEC GTP turnover per delivered
Sec-tRNA with SECISBP2 already engaged. Use a withdrawn subset of free
80S for the waiting state. Count subsequent elongation and termination
as a single delay with ordinary elongation resources buffered. Assume
one Sec per GPX1 chain and rapid assembly into competent sites on
tetramers. Count sites in monomer equivalents, without an added source.

Vary EEFSEC at matched selenophosphate, GTP and waiting input. Count
Sec carriers across PSTK precursor, phosphoseryl, selenocysteinyl and
returned RNA. One chain per ribosome returned. Follow GSSG supply to
GSR and cytosolic peroxide demand alongside PRDX1.
"""

from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_pstk import phosphoseryl
from runs.contributions.l05_catalase import cytosolic
from runs.contributions.l06_cth import gsh
from runs.contributions.l06_gsr import gssg
from runs.contributions.l10_cyclase import gtp, gdp
from runs.contributions.l10_nak import phosphate_c
from runs.contributions.translation import free
from runs.expression_inventory import cytosol
from runs.nuclear_inventory import cell
from runs.protein_turnover import degradation, synthesis


class SecDelivery(Component):
    source = (
        "Assume active PLP-loaded SEPSECS, buffered water and protons. "
        "Match PSTK's 1/T hazard at unit inputs for both synthesis and "
        "delivery. Assume 1 T remaining translation as in Translation."
    )
    synthase: Stock = reads_amount(U)
    factor: Stock = reads_amount(U)
    precursor: Stock = reads_amount(U)
    donor: Stock = reads_amount(U)
    charged: Stock = reads_amount(U)
    returned: Stock = reads_amount(U)
    waiting: Stock = reads_amount(U)
    engaged: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    transfer = parameter(1 / (U * U * T), nonnegative=True)
    delivery = parameter(1 / (U * U * U * T), nonnegative=True)
    completion = parameter(1 / T, nonnegative=True)
    prepare = cycle(rate=transfer * synthase * precursor * donor,
                    per_cycle=[move(1, precursor, charged), spend(1, donor), form(2, pi)], publish_extent=True)
    insert = cycle(rate=delivery * factor * charged * waiting * gtp,
                   per_cycle=[move(1, charged, returned), move(1, waiting, engaged),
                              move(1, gtp, gdp), form(1, pi)], publish_extent=True)
    finish = cycle(rate=completion * engaged,
                   per_cycle=[move(1, engaged, ribosome), form(1, product)], publish_extent=True)


class GlutathionePeroxidase(Component):
    source = (
        "Human GPX1 P07203 EC 1.11.1.9. Buffer water. Assume one "
        "limiting GSH encounter but spend two equivalents. Set unit-input "
        "turnover to 1/T as for cytosolic GSR."
    )
    enzyme: Stock = reads_amount(U)
    peroxide: Stock = reads_amount(U)
    reduced: Stock = reads_amount(U)
    oxidized: Stock = reads_amount(U)
    activity = parameter(1 / (U * U * T), nonnegative=True)
    reduce = cycle(rate=activity * enzyme * peroxide * reduced,
                   per_cycle=[spend(1, peroxide), spend(2, reduced), form(1, oxidized)], publish_extent=True)


sepsecs, eefsec, donor, charged, returned, waiting, engaged, gpx1 = (
    cell.stock(cytosol, name, U) for name in (
        "active_sepsecs", "active_eefsec", "selenophosphate", "selenocysteinyl_trna_sec",
        "free_trna_sec", "gpx1_secisbp2_waiting_80s", "gpx1_after_sec_80s", "active_gpx1_sites",
    )
)
route = SecDelivery(synthase=sepsecs, factor=eefsec, precursor=phosphoseryl, donor=donor,
                    charged=charged, returned=returned, waiting=waiting, engaged=engaged,
                    ribosome=free, product=gpx1, gtp=gtp, gdp=gdp, pi=phosphate_c)
reduction = GlutathionePeroxidase(enzyme=gpx1, peroxide=cytosolic, reduced=gsh, oxidized=gssg)
parts: tuple[Component, ...] = (
    route, reduction, degradation(gpx1, 0.1 / T, source="Borrow GSR 10 T mean active lifetime."),
    *(rule for enzyme in (sepsecs, eefsec) for rule in (
        synthesis(enzyme, 0.1 * U / T, source="Assume steady supply at 1 U."),
        degradation(enzyme, 0.1 / T, source="Assume 10 T active lifetime."),
    )),
)
start: dict[Stock, Quantity] = {
    sepsecs: 1 * U, eefsec: 1 * U, donor: 0 * U, charged: 0 * U, returned: 0 * U,
    waiting: 0 * U, engaged: 0 * U, gpx1: 0 * U,
}
