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
ternary, docked and returned RNA. One chain per ribosome returned. Follow GSSG supply to
GSR and cytosolic peroxide demand alongside PRDX1.

R-HSA-5333615, PMID 35709277. Count one EEFSEC and GTP in each
ternary and docked state. Hydrolysis releases Pi and GDP-bound
factor before accommodation. The accepted particle holds tRNA
through peptide transfer. R-HSA-2408509
(PMIDs 10970870, 11265756) places charged RNA on EEFSEC:GTP.
Human nucleotide binding assays PMID 27708257 support similar
GDP and GTP affinities. Assume equal 2/(U T) association and
2/T departure, with both nucleotide-bound states protected.
At 1 U EEFSEC:GTP use 1/T tRNA capture. Assume 2/T docking at unit ribosomes and 2/T hydrolysis.
Track one GDP until release (assume 2/T without a specific GEF).
Protect occupied factor from retirement. No abortive events.
"""

from cellmodel import share, proportional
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
    primed: Stock = reads_amount(U)
    ternary: Stock = reads_amount(U)
    docked: Stock = reads_amount(U)
    accepted: Stock = reads_amount(U)
    spent: Stock = reads_amount(U)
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
    nucleotide = parameter(2 / (U * T), nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(2 / (U * T), nonnegative=True)
    hydrolysis = parameter(2 / T, nonnegative=True)
    accommodation = parameter(2 / T, nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(factor, capacity=ceiling * factor, grant=proportional)
    completion = parameter(1 / T, nonnegative=True)
    prepare = cycle(rate=transfer * synthase * precursor * donor,
                    per_cycle=[move(1, precursor, charged), spend(1, donor), form(2, pi)], publish_extent=True)
    allocation = share(primed, capacity=ceiling * primed, grant=proportional)
    prime = cycle(rate=nucleotide * factor * gtp,
                  per_cycle=[spend(1, factor), spend(1, gtp), form(1, primed)])
    unprime = cycle(rate=off * primed, per_cycle=[move(1, primed, factor), form(1, gtp)])
    rebind = cycle(rate=nucleotide * factor * gdp,
                   per_cycle=[spend(1, factor), spend(1, gdp), form(1, spent)])
    load = cycle(rate=delivery * primed * charged,
                 per_cycle=[move(1, primed, ternary), spend(1, charged)], publish_extent=True)
    dock = cycle(rate=docking * ternary * waiting,
                 per_cycle=[spend(1, ternary), spend(1, waiting), form(1, docked)])
    hydrolyze = cycle(rate=hydrolysis * docked,
                      per_cycle=[move(1, docked, accepted), form(1, spent), form(1, pi)],
                      publish_extent=True)
    release_gdp = cycle(rate=off * spent, per_cycle=[move(1, spent, factor), form(1, gdp)])
    insert = cycle(rate=accommodation * accepted,
                   per_cycle=[move(1, accepted, engaged), form(1, returned)], publish_extent=True)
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
primed = cell.stock(cytosol, "eefsec_gtp", U)
ternary = cell.stock(cytosol, "eefsec_gtp_sec_trna", U)
docked = cell.stock(cytosol, "gpx1_eefsec_gtp_sec_trna_80s", U)
accepted = cell.stock(cytosol, "gpx1_sec_trna_80s", U)
spent = cell.stock(cytosol, "eefsec_gdp", U)
route = SecDelivery(synthase=sepsecs, factor=eefsec, precursor=phosphoseryl, donor=donor,
                    primed=primed, ternary=ternary, docked=docked, accepted=accepted, spent=spent,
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
    primed: 0 * U, ternary: 0 * U, docked: 0 * U, accepted: 0 * U, spent: 0 * U,
    sepsecs: 1 * U, eefsec: 1 * U, donor: 0 * U, charged: 0 * U, returned: 0 * U,
    waiting: 0 * U, engaged: 0 * U, gpx1: 0 * U,
}
