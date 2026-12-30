"""A selected GPX1 ribosome cohort uses the existing PSTK product.

UniProt Q9HD40 gives SEPSECS stoichiometry. P57772 RHEA:19669 and
PMIDs 27708257, 35709277 motivate one EEFSEC GTP turnover per delivered
Sec-tRNA with SECISBP2 already engaged. Use a withdrawn subset of free
80S for the waiting state. After one resolved eEF2 step count remaining elongation and termination
as a single delay with ordinary elongation resources buffered. Assume
one Sec per GPX1 chain and rapid assembly into competent sites on
tetramers. Count sites in monomer equivalents, without an added source.

Vary EEFSEC at matched selenophosphate, GTP and waiting input. Count
Sec carriers across PSTK precursor, phosphoseryl, selenocysteinyl and
ternary, docked, accepted, engaged, moving, shifted and returned RNA. One chain per ribosome returned. Follow GSSG supply to
GSR and cytosolic peroxide demand alongside PRDX1.

R-HSA-5333615, PMID 35709277. Count one EEFSEC and GTP in each
ternary and docked state. Hydrolysis releases Pi and GDP-bound
factor before accommodation. The accepted particle holds tRNA
through peptide transfer and translocation. R-HSA-2408509
(PMIDs 10970870, 11265756) places charged RNA on EEFSEC:GTP.
Human nucleotide binding assays PMID 27708257 support similar
GDP and GTP affinities. Assume equal 2/(U T) association and
2/T departure, with both nucleotide-bound states protected.
At 1 U EEFSEC:GTP use 1/T tRNA capture. Assume 2/T docking at unit ribosomes and 2/T hydrolysis.
Track one GDP until release (assume 2/T without a specific GEF).
Protect occupied factor from retirement. No abortive events after docking.

R-HSA-2408555. Human SepSecS structure PMID 19608919 shows two
tRNAs per tetramer. Count free PLP-loaded tetramers and complexes
holding one or two Sep-tRNAs. Use equivalent independent sites,
0.5/(U T) capture per site, 0.5/T dissociation and 1/(U T)
transfer per occupied site. Preserve a unit first encounter at
1 U substrate. Both reactions release two phosphates per turnover.
Count two carrier RNAs but only one enzyme in the doubly bound
state. Only free tetramers retire. Use 2/T shared pool access.
"""

from cellmodel import share, proportional
from cellmodel import Component, Quantity, Stock, T, U, cycle, form, move, parameter, reads_amount, spend
from runs.contributions.l04_pstk import phosphoseryl
from runs.contributions import l06_eef2 as elongation
from runs.contributions.l06_ile_delivery import spent_factor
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
    moving: Stock = reads_amount(U)
    shifted: Stock = reads_amount(U)
    eef2: Stock = reads_amount(U)
    eef2_gdp: Stock = reads_amount(U)
    ribosome: Stock = reads_amount(U)
    product: Stock = reads_amount(U)
    gtp: Stock = reads_amount(U)
    gdp: Stock = reads_amount(U)
    pi: Stock = reads_amount(U)
    single: Stock = reads_amount(U)
    double: Stock = reads_amount(U)
    capture = parameter(0.5 / (U * T), nonnegative=True)
    escape = parameter(0.5 / T, nonnegative=True)
    transfer = parameter(1 / (U * T), nonnegative=True)
    nucleotide = parameter(2 / (U * T), nonnegative=True)
    delivery = parameter(1 / (U * T), nonnegative=True)
    docking = parameter(2 / (U * T), nonnegative=True)
    hydrolysis = parameter(2 / T, nonnegative=True)
    accommodation = parameter(2 / T, nonnegative=True)
    off = parameter(2 / T, nonnegative=True)
    ceiling = parameter(2 / T, nonnegative=True)
    access = share(factor, capacity=ceiling * factor, grant=proportional)
    completion = parameter(1 / T, nonnegative=True)
    enzymes = share(synthase, capacity=ceiling * synthase, grant=proportional)
    substrates = share(precursor, capacity=ceiling * precursor, grant=proportional)
    first_access = share(single, capacity=ceiling * single, grant=proportional)
    second_access = share(double, capacity=ceiling * double, grant=proportional)
    donors = share(donor, capacity=ceiling * donor, grant=proportional)
    first = cycle(rate=2 * capture * synthase * precursor,
                  per_cycle=[move(1, synthase, single), spend(1, precursor)])
    second = cycle(rate=capture * single * precursor,
                   per_cycle=[move(1, single, double), spend(1, precursor)])
    unbind = cycle(rate=escape * single,
                   per_cycle=[move(1, single, synthase), form(1, precursor)])
    drop_one = cycle(rate=2 * escape * double,
                     per_cycle=[move(1, double, single), form(1, precursor)])
    prepare = cycle(rate=transfer * single * donor,
                    per_cycle=[move(1, single, synthase), spend(1, donor), form(1, charged),
                               form(2, pi)], publish_extent=True)
    prepare_pair = cycle(rate=2 * transfer * double * donor,
                         per_cycle=[move(1, double, single), spend(1, donor), form(1, charged),
                                    form(2, pi)], publish_extent=True)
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
                   per_cycle=[move(1, accepted, engaged)], publish_extent=True)
    # P13639 PMID 26593721 and 30517857, R-HSA-156915. Borrow
    # l06_ile_delivery recruitment and its shared GDP return. Count
    # one eEF2 and GTP in moving. Retain Sec-tRNA after the A to P
    # shift until pooled further extension and release. Compare GPX1
    # and GSSG supply across available eEF2 at matched Sec delivery.
    recruitment = parameter(4 / (U * U * T), nonnegative=True)
    recruit = cycle(rate=recruitment * engaged * eef2 * gtp,
                    per_cycle=[move(1, engaged, moving), spend(1, eef2), spend(1, gtp)])
    shift = cycle(rate=elongation.step.turnover * moving,
                  per_cycle=[move(1, moving, shifted), form(1, eef2_gdp), form(1, pi)],
                  publish_extent=True)
    finish = cycle(rate=completion * shifted,
                   per_cycle=[move(1, shifted, ribosome), form(1, product), form(1, returned)], publish_extent=True)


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
single = cell.stock(cytosol, "sepsecs_one_sep_trna", U)
double = cell.stock(cytosol, "sepsecs_two_sep_trna", U)
primed = cell.stock(cytosol, "eefsec_gtp", U)
ternary = cell.stock(cytosol, "eefsec_gtp_sec_trna", U)
docked = cell.stock(cytosol, "gpx1_eefsec_gtp_sec_trna_80s", U)
accepted = cell.stock(cytosol, "gpx1_sec_trna_80s", U)
spent = cell.stock(cytosol, "eefsec_gdp", U)
moving = cell.stock(cytosol, "gpx1_sec_eef2_gtp_80s", U)
shifted = cell.stock(cytosol, "gpx1_after_sec_shift_80s", U)
route = SecDelivery(single=single, double=double,
                    moving=moving, shifted=shifted, eef2=elongation.active, eef2_gdp=spent_factor,
                    synthase=sepsecs, factor=eefsec, precursor=phosphoseryl, donor=donor,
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
    moving: 0 * U, shifted: 0 * U,
    single: 0 * U, double: 0 * U,
    primed: 0 * U, ternary: 0 * U, docked: 0 * U, accepted: 0 * U, spent: 0 * U,
    sepsecs: 1 * U, eefsec: 1 * U, donor: 0 * U, charged: 0 * U, returned: 0 * U,
    waiting: 0 * U, engaged: 0 * U, gpx1: 0 * U,
}


from runs.protein_lifetimes import lifetime as measured_lifetime

life_eefsec = measured_lifetime("EEFSEC", eefsec)
parts = life_eefsec.renew(parts)
start.update(life_eefsec.start)
